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


class TestWithinPopulationPlots(TestCase):
    def run_plot(self, script, genes, groups):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            files = []
            for index, names in enumerate(genes.values()):
                path = folder / f"{index}.outlier.genes"
                path.write_text("Gene\n" + "\n".join(names) + "\n")
                files.append(path)

            output = SimpleNamespace(
                plot=folder / "plot.svg", table=folder / "plot.tsv"
            )
            job = SimpleNamespace(
                input=SimpleNamespace(genes=files),
                params=SimpleNamespace(
                    populations=list(genes),
                    population_groups=groups,
                    max_intersections=15,
                    title="Outlier genes",
                ),
                output=output,
                log=[folder / "plot.log"],
            )
            with patch("sys.stdout"), patch("sys.stderr"):
                run_path(
                    f"workflow/scripts/visualization/{script}.py",
                    init_globals={"snakemake": job},
                )

            self.assertIn("<svg", output.plot.read_text())
            return pd.read_csv(output.table, sep="\t")

    def test_overlapping_groups(self):
        genes = {"YRI": ["A", "B"], "CHS": ["B", "C"]}
        groups = {
            "AFR": {"color": "black", "populations": ["YRI"]},
            "ALL": {"color": "gold", "populations": ["CHS", "YRI"]},
        }
        table = self.run_plot("plot_wp_matrix", genes, groups)
        self.assertEqual(len(table), 4)
        self.assertEqual(table.loc[0, "population_1"], "YRI")
        matrix = table.pivot(
            index="population_1", columns="population_2", values="n_genes"
        )
        self.assertEqual(matrix.loc["YRI", "CHS"], 1)
        self.assertEqual(matrix.loc["CHS", "YRI"], 1)
        self.assertEqual(matrix.loc["YRI", "YRI"], 2)

        table = self.run_plot("plot_upset", genes, groups)
        self.assertEqual(
            table.set_index("groups")["n_genes"].to_dict(),
            {"AFR": 1, "ALL": 1, "AFR&ALL": 1},
        )

    def test_population_named_after_group(self):
        genes = {"YRI": ["A", "B"], "AFR": ["B", "C"]}
        groups = {"AFR": {"color": "black", "populations": ["YRI"]}}
        table = self.run_plot("plot_upset", genes, groups)
        self.assertEqual(
            table.set_index("groups")["n_genes"].to_dict(),
            {"AFR": 1, "AFR (population)": 1, "AFR&AFR (population)": 1},
        )

    def test_reserved_column_name(self):
        genes = {"id": ["A", "B"], "_id": ["B", "C"]}
        table = self.run_plot("plot_upset", genes, {})
        self.assertEqual(len(table), 3)
        self.assertEqual(table["n_genes"].sum(), 3)
        self.assertEqual(table["degree"].sum(), 4)
