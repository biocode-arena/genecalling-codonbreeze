#!/usr/bin/env python3
from __future__ import annotations

import argparse
import bisect
import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASES = frozenset("ACGT")
STARTS = frozenset(("ATG", "GTG", "TTG"))
STANDARD_STOPS = frozenset(("TAA", "TAG", "TGA"))
STOP_TABLES = {
    "standard": frozenset(("TAA", "TAG", "TGA")),
    "tga_sense": frozenset(("TAA", "TAG")),
    "tag_sense": frozenset(("TAA", "TGA")),
}
SOURCE = "CodonBreeze"


@dataclass(slots=True)
class Contig:
    name: str
    seq: str
    rc: str
    gc: float


@dataclass(slots=True)
class Candidate:
    contig: int
    strand: str
    o_start: int
    o_stop: int
    left: int
    right: int
    stop: int
    partial5: bool
    length: int
    start_score: float
    coding_score: float = 0.0
    score: float = 0.0


class HexamerModel:
    def __init__(self, scores: list[dict[str, float]], default: float) -> None:
        self.scores = scores
        self.default = default

    def score(self, seq: str, start: int, stop_exclusive: int) -> float:
        end = stop_exclusive - 3
        if end - start < 24:
            return -0.25
        total = 0.0
        seen = 0
        last = end - 5
        for pos in range(start, last):
            word = seq[pos : pos + 6]
            if set(word) <= BASES:
                total += self.scores[(pos - start) % 3].get(word, self.default)
                seen += 1
        if seen == 0:
            return -0.5
        return total / seen


def read_fasta(path: Path) -> list[Contig]:
    contigs: list[Contig] = []
    name: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        if name is None:
            return
        seq = "".join(chunks).upper()
        seq = "".join(base if base in BASES else "N" for base in seq)
        good = [base for base in seq if base in BASES]
        gc = 0.5 if not good else (good.count("G") + good.count("C")) / len(good)
        contigs.append(Contig(name, seq, seq.translate(COMPLEMENT)[::-1].upper(), gc))

    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                flush()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    flush()
    return contigs


def oriented(contig: Contig, strand: str) -> str:
    return contig.seq if strand == "+" else contig.rc


def coordinates(n: int, strand: str, start: int, stop_exclusive: int) -> tuple[int, int, int]:
    if strand == "+":
        return start + 1, stop_exclusive, stop_exclusive
    left = n - stop_exclusive + 1
    right = n - start
    return left, right, left


def rbs_score(seq: str, start: int) -> float:
    left = max(0, start - 22)
    right = max(0, start - 3)
    upstream = seq[left:right]
    best = 0.0
    for motif, weight in (
        ("AGGAGG", 2.3),
        ("GGAGG", 2.0),
        ("AGGAG", 1.8),
        ("GAGG", 1.25),
        ("GGAG", 1.15),
        ("AGGA", 1.10),
    ):
        at = upstream.find(motif)
        while at != -1:
            gap = start - (left + at + len(motif))
            spacing = max(0.0, 1.0 - abs(gap - 7) / 9)
            best = max(best, weight * (0.55 + 0.45 * spacing))
            at = upstream.find(motif, at + 1)
    return best


def start_score(seq: str, start: int, stop_exclusive: int) -> float:
    codon = seq[start : start + 3]
    codon_score = 1.05 if codon == "ATG" else 0.45 if codon == "GTG" else 0.0
    length = stop_exclusive - start
    return codon_score + rbs_score(seq, start) + 0.85 * math.log(max(1.0, length / 90.0))


def enumerate_candidates(
    contigs: list[Contig],
    stops: frozenset[str],
    min_nt: int,
    partial_min_nt: int,
) -> list[Candidate]:
    candidates: list[Candidate] = []
    for ci, contig in enumerate(contigs):
        n = len(contig.seq)
        for strand in ("+", "-"):
            seq = oriented(contig, strand)
            for frame in range(3):
                starts: list[int] = []
                seg_start = frame
                for pos in range(frame, n - 2, 3):
                    codon = seq[pos : pos + 3]
                    if codon in stops:
                        stop_exclusive = pos + 3
                        max_start = stop_exclusive - min_nt
                        usable = [s for s in starts if s <= max_start]
                        if usable:
                            first = usable[0]
                            best = max(
                                usable,
                                key=lambda s: start_score(seq, s, stop_exclusive)
                                - 0.004 * (s - first),
                            )
                            left, right, stop = coordinates(n, strand, best, stop_exclusive)
                            candidates.append(
                                Candidate(
                                    ci,
                                    strand,
                                    best,
                                    stop_exclusive,
                                    left,
                                    right,
                                    stop,
                                    False,
                                    stop_exclusive - best,
                                    start_score(seq, best, stop_exclusive),
                                )
                            )
                        elif seg_start == frame and stop_exclusive - seg_start >= partial_min_nt:
                            left, right, stop = coordinates(n, strand, seg_start, stop_exclusive)
                            candidates.append(
                                Candidate(
                                    ci,
                                    strand,
                                    seg_start,
                                    stop_exclusive,
                                    left,
                                    right,
                                    stop,
                                    True,
                                    stop_exclusive - seg_start,
                                    -0.35,
                                )
                            )
                        starts.clear()
                        seg_start = stop_exclusive
                    elif codon in STARTS:
                        starts.append(pos)
    return candidates


def overlap(a: Candidate, b: Candidate) -> int:
    if a.contig != b.contig:
        return 0
    return max(0, min(a.right, b.right) - max(a.left, b.left) + 1)


def choose_seed_orfs(candidates: list[Candidate], contigs: list[Contig]) -> list[Candidate]:
    total = sum(len(c.seq) for c in contigs)
    if total < 80_000:
        min_len = 180
    elif total < 250_000:
        min_len = 300
    else:
        min_len = 720
    masks = [bytearray(len(c.seq)) for c in contigs]
    seeds: list[Candidate] = []
    for cand in sorted(
        (c for c in candidates if not c.partial5 and c.length >= min_len),
        key=lambda c: c.length,
        reverse=True,
    ):
        mask = masks[cand.contig]
        if sum(mask[cand.left - 1 : cand.right]) <= 60:
            seeds.append(cand)
            mask[cand.left - 1 : cand.right] = b"\1" * cand.length
    if len(seeds) < 12:
        seeds = sorted(
            (c for c in candidates if not c.partial5 and c.length >= 120),
            key=lambda c: c.length,
            reverse=True,
        )[:80]
    return seeds


def count_background(contigs: list[Contig], subset: set[int] | None = None) -> dict[str, int]:
    counts: dict[str, int] = defaultdict(int)
    for ci, contig in enumerate(contigs):
        if subset is not None and ci not in subset:
            continue
        for seq in (contig.seq, contig.rc):
            for pos in range(0, len(seq) - 5):
                word = seq[pos : pos + 6]
                if set(word) <= BASES:
                    counts[word] += 1
    return counts


def train_model(
    contigs: list[Contig],
    candidates: list[Candidate],
    subset: set[int] | None = None,
) -> HexamerModel:
    eligible = [c for c in candidates if subset is None or c.contig in subset]
    seeds = choose_seed_orfs(eligible, contigs)
    bg = count_background(contigs, subset)
    bg_total = sum(bg.values()) + 4096
    phase_counts: list[dict[str, int]] = [defaultdict(int), defaultdict(int), defaultdict(int)]
    phase_totals = [0, 0, 0]
    for cand in seeds:
        seq = oriented(contigs[cand.contig], cand.strand)
        end = cand.o_stop - 3
        for pos in range(cand.o_start, end - 5):
            word = seq[pos : pos + 6]
            if set(word) <= BASES:
                phase = (pos - cand.o_start) % 3
                phase_counts[phase][word] += 1
                phase_totals[phase] += 1

    logs: list[dict[str, float]] = [{}, {}, {}]
    words = list(bg)
    for a in "ACGT":
        for b in "ACGT":
            for c in "ACGT":
                for d in "ACGT":
                    for e in "ACGT":
                        for f in "ACGT":
                            word = a + b + c + d + e + f
                            if word not in bg:
                                words.append(word)
                                bg[word] = 0

    pseudo_total = 200.0
    for phase in range(3):
        denom = phase_totals[phase] + pseudo_total
        for word in words:
            bg_prob = (bg[word] + 1.0) / bg_total
            coding_prob = (phase_counts[phase][word] + pseudo_total * bg_prob) / denom
            logs[phase][word] = math.log(coding_prob / bg_prob)
    return HexamerModel(logs, -1.0)


def gc_buckets(contigs: list[Contig]) -> list[set[int]]:
    if len(contigs) < 12 or sum(len(c.seq) for c in contigs) < 1_000_000:
        return []
    ordered = sorted(range(len(contigs)), key=lambda i: contigs[i].gc)
    target = sum(len(c.seq) for c in contigs) / 4
    buckets: list[set[int]] = []
    current: set[int] = set()
    current_bp = 0
    for ci in ordered:
        current.add(ci)
        current_bp += len(contigs[ci].seq)
        if current_bp >= target and len(buckets) < 3:
            buckets.append(current)
            current = set()
            current_bp = 0
    if current:
        buckets.append(current)
    return [b for b in buckets if sum(len(contigs[i].seq) for i in b) >= 300_000]


def score_candidates(
    contigs: list[Contig],
    candidates: list[Candidate],
    model: HexamerModel,
    bucket_models: list[tuple[set[int], HexamerModel]],
) -> None:
    model_by_contig: dict[int, HexamerModel] = {}
    for bucket, bucket_model in bucket_models:
        for ci in bucket:
            model_by_contig[ci] = bucket_model
    for cand in candidates:
        seq = oriented(contigs[cand.contig], cand.strand)
        use_model = model_by_contig.get(cand.contig, model)
        cand.coding_score = use_model.score(seq, cand.o_start, cand.o_stop)
        length_bonus = 0.045 * math.log(max(1.0, cand.length / 120.0))
        short_penalty = max(0.0, (150 - cand.length) / 90.0) * 0.13
        edge_penalty = 0.18 if cand.partial5 else 0.0
        cand.score = (
            cand.coding_score
            + 0.055 * cand.start_score
            + length_bonus
            - short_penalty
            - edge_penalty
        )


def selected_coverage(candidates: list[Candidate], contigs: list[Contig]) -> float:
    masks = [bytearray(len(c.seq)) for c in contigs]
    covered = 0
    for cand in candidates:
        mask = masks[cand.contig]
        covered += cand.length - sum(mask[cand.left - 1 : cand.right])
        mask[cand.left - 1 : cand.right] = b"\1" * cand.length
    total = sum(len(c.seq) for c in contigs)
    return covered / total if total else 0.0


def select_final(candidates: list[Candidate], contigs: list[Contig]) -> list[Candidate]:
    total = sum(len(c.seq) for c in contigs)
    if total < 15_000:
        return select_by_interval(candidates, contigs, -0.32, 75)
    elif total < 220_000:
        min_score = -0.12
        max_overlap_frac = 0.38
    else:
        min_score = 0.05
        max_overlap_frac = 0.30

    masks = [bytearray(len(c.seq)) for c in contigs]
    seen_stops: set[tuple[int, str, int]] = set()
    kept: list[Candidate] = []
    covered = 0
    target = 0.935 if total < 220_000 else 0.905
    for cand in sorted(candidates, key=lambda c: c.score, reverse=True):
        if cand.score < min_score and covered / max(1, total) > 0.78:
            continue
        key = (cand.contig, cand.strand, cand.stop)
        if key in seen_stops:
            continue
        mask = masks[cand.contig]
        already = sum(mask[cand.left - 1 : cand.right])
        max_overlap = 75 if total < 220_000 else 42
        if already > max(max_overlap, int(max_overlap_frac * cand.length)):
            continue
        if cand.score < min_score - 0.08:
            continue
        kept.append(cand)
        seen_stops.add(key)
        new = cand.length - already
        covered += new
        mask[cand.left - 1 : cand.right] = b"\1" * cand.length
        if covered / max(1, total) >= target:
            min_score = max(min_score, cand.score - 0.03)
    return sorted(kept, key=lambda c: (contigs[c.contig].name, c.left, c.right, c.strand))


def select_by_interval(
    candidates: list[Candidate],
    contigs: list[Contig],
    min_score: float,
    max_overlap: int,
) -> list[Candidate]:
    kept: list[Candidate] = []
    by_contig: dict[int, list[Candidate]] = defaultdict(list)
    for cand in candidates:
        if cand.score >= min_score:
            by_contig[cand.contig].append(cand)

    for contig_candidates in by_contig.values():
        ordered = sorted(contig_candidates, key=lambda c: (c.right, c.left))
        rights = [c.right for c in ordered]
        n = len(ordered)
        dp = [0.0] * (n + 1)
        take = [False] * n
        prev = [-1] * n
        for i, cand in enumerate(ordered):
            j = bisect.bisect_right(rights, cand.left + max_overlap, 0, i) - 1
            prev[i] = j
            weight = cand.length * (cand.score - min_score + 0.05)
            if dp[j + 1] + weight > dp[i]:
                dp[i + 1] = dp[j + 1] + weight
                take[i] = True
            else:
                dp[i + 1] = dp[i]

        i = n - 1
        while i >= 0:
            if take[i] and dp[i + 1] > dp[i]:
                kept.append(ordered[i])
                i = prev[i]
            else:
                i -= 1
    return sorted(kept, key=lambda c: (contigs[c.contig].name, c.left, c.right, c.strand))


def sense_rate(contigs: list[Contig], released: str, stops: frozenset[str]) -> tuple[float, int]:
    count = 0
    codons = 0
    min_seg = 300
    for contig in contigs:
        for seq in (contig.seq, contig.rc):
            n = len(seq)
            for frame in range(3):
                seg_start = frame
                for pos in range(frame, n - 2, 3):
                    if seq[pos : pos + 3] in stops:
                        if pos - seg_start >= min_seg:
                            for j in range(seg_start, pos, 3):
                                codons += 1
                                if seq[j : j + 3] == released:
                                    count += 1
                        seg_start = pos + 3
    return (count / codons if codons else 0.0), count


def choose_stop_table(contigs: list[Contig]) -> tuple[str, frozenset[str]]:
    total = sum(len(c.seq) for c in contigs)
    if total < 20_000:
        return "standard", STOP_TABLES["standard"]
    tga_rate, tga_count = sense_rate(contigs, "TGA", STOP_TABLES["tga_sense"])
    tag_rate, tag_count = sense_rate(contigs, "TAG", STOP_TABLES["tag_sense"])
    if (
        total >= 250_000
        and tga_count >= 8
        and tga_rate >= 0.0095
        and tga_rate > tag_rate * 1.45
    ):
        return "tga_sense", STOP_TABLES["tga_sense"]
    if tag_count >= 8 and tag_rate >= 0.005 and tag_rate > tga_rate * 1.20:
        return "tag_sense", STOP_TABLES["tag_sense"]
    return "standard", STOP_TABLES["standard"]


def write_gff(path: Path, contigs: list[Contig], calls: list[Candidate], code_name: str) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write("##gff-version 3\n")
        for idx, cand in enumerate(calls, 1):
            name = contigs[cand.contig].name
            attrs = f"ID=cds{idx};stop_table={code_name};score={cand.score:.3f}"
            out.write(
                f"{name}\t{SOURCE}\tCDS\t{cand.left}\t{cand.right}\t"
                f"{cand.score:.3f}\t{cand.strand}\t0\t{attrs}\n"
            )


def run(genome: Path, output: Path, threads: int) -> None:
    del threads
    contigs = read_fasta(genome)
    code_name, stops = choose_stop_table(contigs)
    total = sum(len(c.seq) for c in contigs)
    min_nt = 60 if total < 100_000 else 90
    candidates = enumerate_candidates(contigs, stops, min_nt, 90)
    model = train_model(contigs, candidates)
    bucket_models = [(b, train_model(contigs, candidates, b)) for b in gc_buckets(contigs)]
    score_candidates(contigs, candidates, model, bucket_models)
    calls = select_final(candidates, contigs)
    output.parent.mkdir(parents=True, exist_ok=True)
    write_gff(output, contigs, calls, code_name)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("genome", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("threads", nargs="?", default="1")
    args = parser.parse_args()
    run(args.genome, args.out, int(args.threads))


if __name__ == "__main__":
    main()
