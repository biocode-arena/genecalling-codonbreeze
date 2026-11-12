# CodonBreeze

CodonBreeze predicts stop-terminated CDS features using phase-specific mean hexamer log odds and input-size-dependent gene selection.

| Fact | Value |
| --- | --- |
| Category | genecalling |
| Built by | GPT-Rosalind 5.5 (xhigh) |
| Source | Python; 444 lines of code |

Rank 17 of 20 in the genecalling Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 57.8 | 83.4 |
| Quality | 71.0 | 95.8 |
| Speed | 17.7 | 35.7 |

## How it works

![CodonBreeze, genecalling, 12 stages: Infer stop codons; Scan six reading frames; Choose each complete start; Add partial edge candidates; Select long training ORFs; Fit the global coding model; Fit models within GC groups; Choose a model per contig; Measure coding potential; Combine candidate scores; Select by interval scheduling; Select genes greedily](docs/flow.svg)

*Figure 1. How CodonBreeze works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

The program reads FASTA contigs and retains standard stops below 20 kb.
Larger inputs can release TAG, or TGA from at least 250 kb, based on their frequencies within long permissive ORFs.
It chooses one start per stop using initiator preferences, upstream motif matches and length terms, allowing partial starts at contig edges.
Long seed ORFs train three phase-specific hexamer tables against background counts from both strands.
Large inputs can receive separate models for GC-sorted contig groups.
Candidate scores combine mean hexamer log odds with start, length and partial-start adjustments.
Inputs below 15 kb use interval scheduling; larger inputs use score-ranked overlap filtering with coverage-dependent thresholds.
GFF3 rows include coordinates, strand, score and the selected stop table.
Ambiguous bases are excluded from hexamer counts but do not split candidate ORFs, so predictions can span ambiguous sequence.

## Design compared with established tools

![CodonBreeze ranks 17 of 20 in genecalling (Combined 57.8, SOTA baseline 83.4). It uses 10 ontology methods; 2 are outside the reference library (2 published in field).](docs/ontology.svg)

*Figure 2. CodonBreeze beside the established genecalling tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to CodonBreeze. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/run.sh` runs the tool. The tool follows the biocode-arena contract for genecalling.

### Run it on your own data

You need the DNA sequences of a genome or of metagenome contigs as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `genome.fna` | The contigs as FASTA text, not compressed. Each header line holds only the contig name, and each name occurs once. |

No argument names the genetic code: the tool chooses it from the sequences.
The benchmark held complete genomes of bacteria and archaea (0.8 to 6 Mb) and of phages (40 to 170 kb), and sets of mixed contigs of 300 bases to 30 kb.
Its genomes used the genetic codes 11, 4 and 25, and some phages read the stop codon TAG as an amino acid.
If the headers of your sequences carry a description after the contig name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' assembly.fa > genome.fna
```

Run the tool with three arguments: the sequences, the output file and the number of threads.

```bash
bash genecalling-codonbreeze/tool/run.sh genome.fna genes.gff3 8
```

`genes.gff3` is a GFF3 file with one `CDS` row for each predicted gene.
The start and the end of a row are 1-based and inclusive, and the interval includes the stop codon.
A gene that runs over the end of a contig is reported up to that end, in whole codons.
The content of the source, score, phase and attributes columns is the choice of the tool.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `2d5135c651fa191f385d8ef1d03d7213e30f85c7f6c6fe0da26c9cb436ea93bd`.
Catalog key: `genecalling/agent/gpt-rosalind-5.5`.


## License

See [LICENSE](LICENSE).
