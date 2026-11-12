# CodonBreeze

CodonBreeze is a small de novo prokaryotic CDS caller.  It reads only the
input FASTA, enumerates open reading frames on both strands, infers whether
`TGA` or `TAG` appears to have been reassigned, trains a three-periodic
hexamer log-odds coding model from long non-overlapping ORFs in the same
input, and greedily keeps high-scoring candidate stops while suppressing
large overlaps that look like shadows.

No GPU code is used.

## Algorithm

- FASTA records are parsed using the first whitespace-delimited header token
  as the GFF3 sequence id.
- Three stop sets are considered: the standard bacterial table
  `TAA/TAG/TGA`, a `TGA`-sense table `TAA/TAG`, and a `TAG`-sense table
  `TAA/TGA`.  A codon is treated as sense when it is frequent inside long ORFs
  that would otherwise be stopped only by the other two codons.
- Candidate CDS stops are all in-frame stop codons reachable from an
  upstream `ATG`, `GTG` or `TTG` without an intervening selected-table stop.
  Candidates at the 5' edge of a contig are allowed even without a start codon.
- Long ORFs are greedily filtered to a non-overlapping seed set.  Their
  oriented coding sequence, excluding the stop codon, is used to count
  hexamers by gene phase.
- The coding model stores a log-odds value for every hexamer and phase against
  a genomic background counted from both strands.  Candidate ORFs are scored
  by their mean hexamer log-odds, with small length, start-codon, motif and
  edge-partial adjustments.
- The start attached to each accepted stop is chosen from local `ATG`, `GTG`
  and `TTG` codons using a light Shine-Dalgarno-like upstream motif score,
  a start-codon preference, and a weak preference for longer coding sequence.
- Final calls in bacterial-sized and ordinary phage inputs are processed in
  descending score order.  A candidate is kept when it does not duplicate a
  stop and does not substantially overlap already selected calls on the same
  contig.  Tiny phage inputs instead use weighted interval scheduling, which
  avoids losing too much of a 5 kb genome to one early greedy choice.
- A single self-trained model is used for complete and small genomes.  Inputs
  with many contigs are also split into GC buckets and each candidate is scored
  with the bucket model for its contig when that bucket has enough seed ORFs;
  this makes short mixed contig sets less dependent on one averaged codon
  table.

## Research references

- The Crassvirales `TAG`-to-glutamine reassignment used by NCBI translation
  table 15 is described in the NCBI genetic-code table and experimentally
  validated for crAss-like phages by Peters et al., Nature Communications
  2022: https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi?chapter=tgencodes
  and https://www.nature.com/articles/s41467-022-32979-6
- The coding-density drop that appears when TAG-recoded phages are translated
  with the standard code is discussed in Yutin et al., Nature Communications
  2021: https://pmc.ncbi.nlm.nih.gov/articles/PMC7886860/

## Commands run

```sh
sed -n '1,220p' ../TASK.md
sed -n '1,520p' ../score.py
find ../dev/mini -maxdepth 3 -type f | sort
chmod +x genecaller/run.sh genecaller/codonbreeze.py
python3 -m py_compile genecaller/codonbreeze.py
for d in ../dev/mini/i*; do item=$(basename "$d"); mkdir -p "tmp_hybrid/$item"; ./genecaller/run.sh "$d/genome.fna" "tmp_hybrid/$item/out.gff3" 8; done
python3 - <<'PY'
import json, sys
from pathlib import Path
sys.path.insert(0, '..')
import score
print(json.dumps(score.score_run(Path('../dev/mini'), Path('tmp_hybrid'), Path('../dev/mini'), None), indent=2))
PY
```
