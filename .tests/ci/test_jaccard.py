# Copyright 2026 Xin Huang and Simon Chen
#
# GNU General Public License v3.0
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, please see
#
#    https://www.gnu.org/licenses/gpl-3.0.en.html


from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

import pandas as pd


class TestJaccardHeatmap(TestCase):
    def test_dataset_and_population_similarity(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            inputs = {
                ("ci:1", "Human", "YRI", "hg19"): ["A", "B"],
                ("ci:1", "Human", "P1", "hg19"): ["C"],
                ("ci:2", "Human", "YRI", "hg19"): ["B", "C"],
                ("pan", "Pan", "P1", "hg38"): ["C"],
            }
            files = []
            for i, genes in enumerate(inputs.values()):
                path = folder / f"{i}.outlier.genes"
                path.write_text("Gene\n" + "\n".join(genes) + "\n")
                files.append(path)

            output = SimpleNamespace(
                dataset_plot=folder / "datasets.svg",
                dataset_table=folder / "datasets.tsv",
                population_plot=folder / "populations.svg",
                population_table=folder / "populations.tsv",
            )
            job = SimpleNamespace(
                input=SimpleNamespace(genes=files),
                params=SimpleNamespace(
                    labels=list(inputs), population_groups={}, title="Jaccard"
                ),
                output=output,
                log=[folder / "plot.log"],
            )
            with patch("sys.stdout"), patch("sys.stderr"):
                run_path(
                    "workflow/scripts/visualization/plot_jaccard_heatmap.py",
                    init_globals={"snakemake": job},
                )

            datasets = pd.read_csv(output.dataset_table, sep="\t", index_col=0)
            pops = pd.read_csv(output.population_table, sep="\t", index_col=0)
            self.assertAlmostEqual(datasets.loc["ci:1", "ci:2"], 2 / 3)
            self.assertEqual(pops.index.tolist(), ["YRI"])
            self.assertAlmostEqual(pops.loc["YRI", "ci:1 vs ci:2"], 1 / 3)
