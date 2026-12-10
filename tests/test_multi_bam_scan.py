"""The multi-species BAM scan must give the rows and opportunities of the pileup scan."""
import csv
import gzip
import json
import random
import subprocess

import pysam
import pytest

from coral.bam_extractor import scan_multi
from coral.multiple_species_mutation_extractor_manager import MultipleSpeciesMutationExtractor
from coral.pileup_manager import mpileup_cmd

CONTIGS = {"chr1": 400, "chr2": 250}
N_SAMPLES = 3
HEADER = ["chromosome", "position", "left", "right"] + [f"taxa{i}" for i in range(N_SAMPLES + 1)]


def _genomes(rng):
    ref = {c: [rng.choice("ACGT") for _ in range(n)] for c, n in CONTIGS.items()}
    ref["chr1"][50] = "N"
    samples = []
    for _ in range(N_SAMPLES):
        g = {c: list(s) for c, s in ref.items()}
        for c, s in g.items():
            for i in rng.sample(range(len(s)), len(s) // 15):
                s[i] = rng.choice("ACGT")
        samples.append(g)
    return ref, samples


def _write_bam(path, genome, rng):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": n} for c, n in CONTIGS.items()]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        k = 0
        for tid, (c, n) in enumerate(CONTIGS.items()):
            for start in range(0, n - 30, 7):
                if 150 <= start <= 170:                       # a coverage gap
                    continue
                seq, cigar = genome[c][start:start + 30], [(0, 30)]
                r = rng.random()
                if r < 0.08:                                  # a 2 bp deletion
                    seq, cigar = genome[c][start:start + 10] + genome[c][start + 12:start + 32], [(0, 10), (2, 2), (0, 20)]
                elif r < 0.16:                                # a 2 bp insertion
                    seq, cigar = genome[c][start:start + 10] + list("AC") + genome[c][start + 10:start + 28], [(0, 10), (1, 2), (0, 18)]
                elif r < 0.22:                                # a read that disagrees with the others
                    seq = list(seq)
                    seq[15] = rng.choice("ACGT")
                read = pysam.AlignedSegment(bam.header)
                read.query_name, read.reference_id, read.reference_start = f"r{k}", tid, start
                read.query_sequence, read.cigartuples, read.mapping_quality = "".join(seq), cigar, 60
                read.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
                bam.write(read)
                k += 1
    pysam.index(path)


@pytest.mark.parametrize("indel_window", [1, 4])
def test_bam_scan_matches_pileup_scan(tmp_path, indel_window):
    rng = random.Random(3)
    ref, samples = _genomes(rng)
    fasta = tmp_path / "ref.fa"
    fasta.write_text("".join(f">{c}\n{''.join(s)}\n" for c, s in ref.items()))
    pysam.faidx(str(fasta))
    bams = []
    for i, g in enumerate(samples):
        bams.append(str(tmp_path / f"s{i}.bam"))
        _write_bam(bams[-1], g, rng)
    pileup = tmp_path / "p.pileup.gz"
    with gzip.open(pileup, "wb") as f:
        f.write(subprocess.run(mpileup_cmd(str(fasta), bams), capture_output=True, check=True).stdout)

    extractor = MultipleSpeciesMutationExtractor(
        pileup_file=str(pileup), output_dir=str(tmp_path), n_species=N_SAMPLES + 1, species_list=["o"],
        mapping={i: f"t{i}" for i in range(N_SAMPLES + 1)}, no_cache=True, verbose=False, indel_window=indel_window)
    pileup_trips = extractor._scan_pileup_serial(str(tmp_path / "p.csv.gz"), str(tmp_path / "p.json"), HEADER)
    bam_trips = scan_multi(str(fasta), bams, str(tmp_path / "b.csv.gz"), str(tmp_path / "b.json"), HEADER,
                           cores=1, indel_window=indel_window, tile_bp=37, verbose=False)

    rows = lambda p: list(csv.reader(gzip.open(p, "rt")))
    assert rows(tmp_path / "b.csv.gz") == rows(tmp_path / "p.csv.gz")
    assert bam_trips == pileup_trips == json.load(open(tmp_path / "b.json"))
    assert len(rows(tmp_path / "p.csv.gz")) > 10
