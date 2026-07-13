from __future__ import annotations

import argparse
import csv
import json
import tempfile
import unittest
from pathlib import Path

from scripts.build_atlas import METHOD_ID, run


class IndependentAtlasTest(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.gtf = self.root / "synthetic.gtf"
        self.fasta = self.root / "synthetic.fa"
        self.gtex = self.root / "synthetic.gct"
        self.output = self.root / "generated"

        self.fasta.write_text(
            ">ENST0001.1|ENSG0001.1|synthetic\n"
            "ATGGCTGCCTAA\n"
            ">ENST0001ALT.1|ENSG0001.1|synthetic\n"
            "ATGGCGGCGTAA\n"
            ">ENST0002.1|ENSG0002.1|synthetic\n"
            "ATGGCGGCGTAG\n",
            encoding="utf-8",
        )
        attrs1 = (
            'gene_id "ENSG0001.1"; transcript_id "ENST0001.1"; '
            'gene_type "protein_coding"; transcript_type "protein_coding"; tag "MANE_Select";'
        )
        attrs1_alt = (
            'gene_id "ENSG0001.1"; transcript_id "ENST0001ALT.1"; '
            'gene_type "protein_coding"; transcript_type "protein_coding"; tag "basic";'
        )
        attrs2 = (
            'gene_id "ENSG0002.1"; transcript_id "ENST0002.1"; '
            'gene_type "protein_coding"; transcript_type "protein_coding"; tag "appris_principal_1";'
        )
        lines = [
            f"chr1\ttest\texon\t1\t12\t.\t+\t.\t{attrs1}",
            f"chr1\ttest\tCDS\t1\t9\t.\t+\t0\t{attrs1}",
            f"chr1\ttest\tstop_codon\t10\t12\t.\t+\t0\t{attrs1}",
            f"chr1\ttest\texon\t21\t32\t.\t+\t.\t{attrs1_alt}",
            f"chr1\ttest\tCDS\t21\t29\t.\t+\t0\t{attrs1_alt}",
            f"chr1\ttest\tstop_codon\t30\t32\t.\t+\t0\t{attrs1_alt}",
            f"chr1\ttest\texon\t100\t111\t.\t-\t.\t{attrs2}",
            f"chr1\ttest\tCDS\t103\t111\t.\t-\t0\t{attrs2}",
            f"chr1\ttest\tstop_codon\t100\t102\t.\t-\t0\t{attrs2}",
        ]
        self.gtf.write_text("\n".join(lines) + "\n", encoding="utf-8")
        self.gtex.write_text(
            "#1.2\n"
            "2\t2\n"
            "Name\tDescription\tLiver\tBrain - Cortex\n"
            "ENSG0001.1\tGene one\t10\t1\n"
            "ENSG0002.1\tGene two\t1\t10\n",
            encoding="utf-8",
        )

    def tearDown(self) -> None:
        self.temp.cleanup()

    def args(self, accepted: bool = True) -> argparse.Namespace:
        return argparse.Namespace(
            gtex_gct=self.gtex,
            gencode_gtf=self.gtf,
            gencode_transcripts=self.fasta,
            gtex_release="synthetic-v8",
            gencode_release="synthetic-1",
            gtex_access_date="2026-07-14",
            gencode_access_date="2026-07-14",
            gtex_source_url="https://example.test/gtex.gct",
            gencode_gtf_url="https://example.test/gencode.gtf",
            gencode_transcripts_url="https://example.test/gencode.fa",
            accept_gtex_license=accepted,
            copyright_holder="GenePad",
            output_dir=self.output,
        )

    def test_independent_build_and_representative_selection(self) -> None:
        manifest = run(self.args())
        self.assertEqual(manifest["method_id"], METHOD_ID)
        self.assertEqual(manifest["dimensions"], {"contexts": 3, "codons": 64, "long_table_rows": 192})
        selected = manifest["diagnostics"]["transcript_selection"]["selected_transcripts"]
        self.assertEqual(selected["ENSG0001"], "ENST0001")
        self.assertEqual(selected["ENSG0002"], "ENST0002")

        with (self.output / "tissue_codon_preferences.csv").open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        liver_gct = next(row for row in rows if row["tissue"] == "Liver" and row["codon"] == "GCT")
        liver_gcg = next(row for row in rows if row["tissue"] == "Liver" and row["codon"] == "GCG")
        brain_gct = next(row for row in rows if row["tissue"] == "Brain - Cortex" and row["codon"] == "GCT")
        brain_gcg = next(row for row in rows if row["tissue"] == "Brain - Cortex" and row["codon"] == "GCG")
        self.assertEqual(float(liver_gct["weighted_count"]), 10.0)
        self.assertEqual(float(liver_gcg["weighted_count"]), 2.0)
        self.assertEqual(float(brain_gct["weighted_count"]), 1.0)
        self.assertEqual(float(brain_gcg["weighted_count"]), 20.0)

    def test_provenance_excludes_tissue_cocoputs_data(self) -> None:
        run(self.args())
        provenance = json.loads((self.output / "provenance.json").read_text(encoding="utf-8"))
        self.assertIn("TissueCoCoPUTs data files", provenance["excluded_sources"])
        self.assertIn(
            "doi:10.1016/j.jmb.2020.01.011",
            provenance["method"]["scientific_method_reference"],
        )
        self.assertIn("GTEx", provenance["method"]["numerical_input_sources"])
        self.assertIn("GENCODE", provenance["method"]["numerical_input_sources"])
        serialized = json.dumps(provenance)
        self.assertNotIn("dnahive.fda.gov/dna.cgi?cmd=objFile", serialized)
        self.assertNotIn("source_object_id", serialized)
        attribution = (self.output / "ATTRIBUTION.txt").read_text(encoding="utf-8")
        self.assertIn("GTEx Portal on 2026-07-14", attribution)
        self.assertIn("may not reflect the most current", attribution)
        self.assertIn("do not endorse this product", attribution)
        self.assertIn("follows the methodology publicly described by TissueCoCoPUTs", attribution)
        self.assertIn("TissueCoCoPUTs tables are not numerical inputs", attribution)

    def test_gtex_license_acknowledgement_is_required(self) -> None:
        with self.assertRaisesRegex(ValueError, "accept-gtex-license"):
            run(self.args(accepted=False))

    def test_frequency_and_synonymous_invariants(self) -> None:
        run(self.args())
        with (self.output / "tissue_codon_preferences.csv").open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        for tissue in {row["tissue"] for row in rows}:
            tissue_rows = [row for row in rows if row["tissue"] == tissue]
            self.assertAlmostEqual(sum(float(row["frequency_per_1000"]) for row in tissue_rows), 1000.0, places=7)
            amino_acids = {row["amino_acid_1"] for row in tissue_rows if float(row["weighted_count"]) > 0}
            for amino_acid in amino_acids:
                family = [row for row in tissue_rows if row["amino_acid_1"] == amino_acid]
                self.assertAlmostEqual(sum(float(row["synonymous_fraction"]) for row in family), 1.0, places=7)
                self.assertAlmostEqual(max(float(row["cai_weight"]) for row in family), 1.0, places=7)


if __name__ == "__main__":
    unittest.main()
