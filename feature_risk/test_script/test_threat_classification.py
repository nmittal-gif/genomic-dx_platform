"""Unit tests for feature_risk/src/threat_classification.py.

The tests cover CLI/config handling, gene-column matching, threat category
assignment, plot/output file contracts, registry finalization, statistical
analysis, high-risk reservoir selection, and mobilome visualizations. Each test
function is numbered from 1 for review-sheet traceability.
"""

import json
from types import SimpleNamespace

import pandas as pd
import pytest

from conftest import load_pipeline_module


module = load_pipeline_module(
    "feature_risk/src/threat_classification.py",
    "feature_risk_threat_classification",
)


def _organism_config():
    """Return a compact organism config used by multiple classification tests."""

    return {
        "categories": {
            "baseline": {"score": 0},
            "typical_pathogen": {"score": 1},
            "high_risk": {"score": 2},
            "super_hybrid": {"score": 3},
        },
        "mdr_threshold": 2,
        "virulence_genes": {
            "high_risk": ["stx2a"],
            "moderate_risk": ["eae"],
        },
        "amr_genes": {
            "last_resort": ["blaNDM"],
            "common_amr": ["tetA", "sul1"],
        },
    }


def _registry_rows():
    """Return compact registry rows with the columns required by plotting and selection helpers."""

    return [
        {
            "accession": "ACC3",
            "Threat_Level": "super_hybrid",
            "Threat_Category": 3,
            "organism": "E coli",
            "Plasmid_Burden": 2,
            "Virulence_Burden": 4,
            "AMR_Burden": 5,
            "Last_Resort_AMR_Count": 2,
            "Last_Resort_AMR_Genes": "blaNDM_1,blaCTX-M-15",
            "High_Risk_Stx_Count": 1,
            "High_Risk_Stx_Genes": "stx2A",
            "All_Plasmid_Replicons": "IncFIB,IncFIA",
        },
        {
            "accession": "ACC2",
            "Threat_Level": "high_risk",
            "Threat_Category": 2,
            "organism": "E coli",
            "Plasmid_Burden": 1,
            "Virulence_Burden": 3,
            "AMR_Burden": 4,
            "Last_Resort_AMR_Count": 1,
            "Last_Resort_AMR_Genes": "blaNDM_5",
            "High_Risk_Stx_Count": 0,
            "High_Risk_Stx_Genes": "None",
            "All_Plasmid_Replicons": "IncFIB",
        },
        {
            "accession": "ACC1",
            "Threat_Level": "typical_pathogen",
            "Threat_Category": 1,
            "organism": "E coli",
            "Plasmid_Burden": 0,
            "Virulence_Burden": 2,
            "AMR_Burden": 1,
            "Last_Resort_AMR_Count": 0,
            "Last_Resort_AMR_Genes": "None",
            "High_Risk_Stx_Count": 0,
            "High_Risk_Stx_Genes": "None",
            "All_Plasmid_Replicons": "None",
        },
        {
            "accession": "ACC0",
            "Threat_Level": "baseline",
            "Threat_Category": 0,
            "organism": "E coli",
            "Plasmid_Burden": 1,
            "Virulence_Burden": 0,
            "AMR_Burden": 1,
            "Last_Resort_AMR_Count": 0,
            "Last_Resort_AMR_Genes": "None",
            "High_Risk_Stx_Count": 0,
            "High_Risk_Stx_Genes": "None",
            "All_Plasmid_Replicons": "IncFIA",
        },
    ]


@pytest.mark.positive
@pytest.mark.category("CLI parsing")
def test_01_parse_arguments_reads_all_required_cli_values(monkeypatch):
    """Test 1: parse_arguments should read all threat classification CLI inputs."""

    # Simulate a complete invocation without launching a subprocess.
    monkeypatch.setattr(
        "sys.argv",
        [
            "threat_classification.py",
            "--organism",
            "E coli",
            "--virulence",
            "virulence.tsv",
            "--amr",
            "amr.tsv",
            "--plasmid",
            "plasmid.tsv",
            "--config",
            "config.json",
            "--outdir",
            "out",
        ],
    )

    args = module.parse_arguments()

    assert args.organism == "E coli"
    assert args.virulence == "virulence.tsv"
    assert args.amr == "amr.tsv"
    assert args.plasmid == "plasmid.tsv"
    assert args.config == "config.json"
    assert args.outdir == "out"


@pytest.mark.positive
@pytest.mark.category("Config")
def test_02_load_config_returns_organism_config_and_full_config(tmp_path):
    """Test 2: load_config should return the selected organism config followed by the full JSON config."""

    config_path = tmp_path / "feature_risk_config.json"
    config = {"organisms": {"E coli": _organism_config()}, "risk_category": {}}
    config_path.write_text(json.dumps(config), encoding="utf-8")

    # The function intentionally returns organism_config first and full config second.
    organism_config, full_config = module.load_config(str(config_path), "E coli")

    assert organism_config == _organism_config()
    assert full_config == config


@pytest.mark.negative
@pytest.mark.category("Config")
def test_03_load_config_raises_for_missing_organism(tmp_path):
    """Test 3: load_config should raise ValueError when the requested organism is missing."""

    config_path = tmp_path / "feature_risk_config.json"
    config_path.write_text(json.dumps({"organisms": {"E coli": {}}}), encoding="utf-8")

    # Missing organism rules should not silently use a different organism block.
    with pytest.raises(ValueError, match="Organism 'Salmonella' not found"):
        module.load_config(str(config_path), "Salmonella")


@pytest.mark.positive
@pytest.mark.category("Gene matching")
def test_04_get_matching_columns_finds_unique_case_insensitive_substring_matches():
    """Test 4: get_matching_columns should match configured genes against DataFrame columns case-insensitively."""

    df = pd.DataFrame(columns=["#FILE", "Stx2A_hits", "blaNDM_1", "blaNDM_variant", "other"])

    # Duplicate query matches should collapse to a unique list of real column names.
    matches = module.get_matching_columns(df, ["stx2a", "NDM", "ndm"])

    assert set(matches) == {"Stx2A_hits", "blaNDM_1", "blaNDM_variant"}


@pytest.mark.edge_case
@pytest.mark.category("Gene matching")
def test_05_get_matching_columns_returns_empty_list_when_no_genes_match():
    """Test 5: get_matching_columns should return an empty list when no configured gene appears in the columns."""

    df = pd.DataFrame(columns=["#FILE", "NUM_FOUND", "unrelated_gene"])

    # No match is a valid configuration/data combination and should not raise.
    matches = module.get_matching_columns(df, ["stx2a", "blaNDM"])

    assert matches == []


@pytest.mark.positive
@pytest.mark.category("Classification")
def test_06_classify_genomes_assigns_all_threat_levels(tmp_path):
    """Test 6: classify_genomes should assign baseline, typical, high-risk, and super-hybrid categories."""

    virulence_path = tmp_path / "virulence.tsv"
    amr_path = tmp_path / "amr.tsv"
    pd.DataFrame(
        [
            {"#FILE": "/data/g_super.fna", "NUM_FOUND": 1, "stx2A": "hit", "eae": "."},
            {"#FILE": "/data/g_high_vir.fna", "NUM_FOUND": 1, "stx2A": "hit", "eae": "."},
            {"#FILE": "/data/g_high_lr.fna", "NUM_FOUND": 0, "stx2A": ".", "eae": "."},
            {"#FILE": "/data/g_high_mdr.fna", "NUM_FOUND": 1, "stx2A": ".", "eae": "hit"},
            {"#FILE": "/data/g_typical.fna", "NUM_FOUND": 1, "stx2A": ".", "eae": "hit"},
            {"#FILE": "/data/g_base.fna", "NUM_FOUND": 0, "stx2A": ".", "eae": "."},
        ]
    ).to_csv(virulence_path, sep="\t", index=False)
    pd.DataFrame(
        [
            {"#FILE": "/data/g_super.fna", "NUM_FOUND": 1, "blaNDM": "hit", "tetA": ".", "sul1": "."},
            {"#FILE": "/data/g_high_vir.fna", "NUM_FOUND": 0, "blaNDM": ".", "tetA": ".", "sul1": "."},
            {"#FILE": "/data/g_high_lr.fna", "NUM_FOUND": 1, "blaNDM": "hit", "tetA": ".", "sul1": "."},
            {"#FILE": "/data/g_high_mdr.fna", "NUM_FOUND": 2, "blaNDM": ".", "tetA": "hit", "sul1": "hit"},
            {"#FILE": "/data/g_typical.fna", "NUM_FOUND": 1, "blaNDM": ".", "tetA": "hit", "sul1": "."},
            {"#FILE": "/data/g_base.fna", "NUM_FOUND": 0, "blaNDM": ".", "tetA": ".", "sul1": "."},
        ]
    ).to_csv(amr_path, sep="\t", index=False)

    # The synthetic rows intentionally exercise each np.select branch.
    result = module.classify_genomes(
        str(virulence_path),
        str(amr_path),
        _organism_config(),
        "Escherichia coli",
    )

    levels = dict(zip(result["#FILE"], result["Threat_Level"]))
    categories = dict(zip(result["#FILE"], result["Threat_Category"]))
    assert levels == {
        "g_super": "super_hybrid",
        "g_high_vir": "high_risk",
        "g_high_lr": "high_risk",
        "g_high_mdr": "high_risk",
        "g_typical": "typical_pathogen",
        "g_base": "baseline",
    }
    assert categories == {
        "g_super": 3,
        "g_high_vir": 2,
        "g_high_lr": 2,
        "g_high_mdr": 2,
        "g_typical": 1,
        "g_base": 0,
    }
    assert list(result.columns[:4]) == ["#FILE", "Threat_Level", "Threat_Category", "organism"]


@pytest.mark.edge_case
@pytest.mark.category("Classification")
def test_07_classify_genomes_defaults_to_baseline_when_config_matches_no_columns(tmp_path):
    """Test 7: classify_genomes should assign baseline when configured genes are absent from input matrices."""

    virulence_path = tmp_path / "virulence.tsv"
    amr_path = tmp_path / "amr.tsv"
    pd.DataFrame([{"#FILE": "sample.fna", "NUM_FOUND": 1, "eae": "hit"}]).to_csv(
        virulence_path,
        sep="\t",
        index=False,
    )
    pd.DataFrame([{"#FILE": "sample.fna", "NUM_FOUND": 1, "tetA": "hit"}]).to_csv(
        amr_path,
        sep="\t",
        index=False,
    )
    config = _organism_config()
    config["virulence_genes"] = {"high_risk": ["missing_hr"], "moderate_risk": ["missing_mr"]}
    config["amr_genes"] = {"last_resort": ["missing_lr"], "common_amr": ["missing_common"]}

    # With no matching columns, all vector masks should be false.
    result = module.classify_genomes(str(virulence_path), str(amr_path), config, "E coli")

    assert result.loc[0, "Threat_Level"] == "baseline"
    assert result.loc[0, "Threat_Category"] == 0


@pytest.mark.negative
@pytest.mark.category("Classification")
def test_08_classify_genomes_raises_when_merge_produces_empty_dataframe(tmp_path):
    """Test 8: classify_genomes should raise ValueError when no rows are available after loading inputs."""

    virulence_path = tmp_path / "virulence.tsv"
    amr_path = tmp_path / "amr.tsv"
    pd.DataFrame(columns=["#FILE", "NUM_FOUND", "stx2A", "eae"]).to_csv(
        virulence_path,
        sep="\t",
        index=False,
    )
    pd.DataFrame(columns=["#FILE", "NUM_FOUND", "blaNDM", "tetA"]).to_csv(
        amr_path,
        sep="\t",
        index=False,
    )

    # Empty classification output is treated as a pipeline failure.
    with pytest.raises(ValueError, match="empty dataframe"):
        module.classify_genomes(str(virulence_path), str(amr_path), _organism_config(), "E coli")


@pytest.mark.negative
@pytest.mark.category("Classification")
def test_09_classify_genomes_raises_for_missing_input_file(tmp_path):
    """Test 9: classify_genomes should propagate file-read failures for missing input matrices."""

    amr_path = tmp_path / "amr.tsv"
    pd.DataFrame([{"#FILE": "sample.fna", "NUM_FOUND": 0}]).to_csv(amr_path, sep="\t", index=False)

    # A missing virulence file should surface as FileNotFoundError.
    with pytest.raises(FileNotFoundError):
        module.classify_genomes(str(tmp_path / "missing.tsv"), str(amr_path), _organism_config(), "E coli")


@pytest.mark.positive
@pytest.mark.category("Threat plots")
def test_10_visualize_threat_distribution_writes_bar_and_pie_charts(tmp_path):
    """Test 10: visualize_threat_distribution should create bar and pie chart PNG outputs."""

    plot_df = pd.DataFrame(
        {"Threat_Level": ["baseline", "typical_pathogen", "high_risk", "super_hybrid", "high_risk"]}
    )

    # The plotting contract is verified by the expected output files.
    module.visualize_threat_distribution(plot_df, str(tmp_path))

    assert (tmp_path / "Genome_Threat_Distribution_Barplot.png").exists()
    assert (tmp_path / "Genome_Threat_Distribution_Piechart.png").exists()


@pytest.mark.edge_case
@pytest.mark.category("Threat plots")
def test_11_visualize_threat_distribution_catches_plotting_errors(capsys, tmp_path):
    """Test 11: visualize_threat_distribution should catch plotting errors and print an error message."""

    plot_df = pd.DataFrame({"not_threat_level": ["baseline"]})

    # A malformed plotting dataframe should not raise out of the function.
    module.visualize_threat_distribution(plot_df, str(tmp_path))

    assert "ERROR during visualization" in capsys.readouterr().out


@pytest.mark.positive
@pytest.mark.category("Threat registry")
def test_12_finalize_threat_registry_calculates_burdens_and_exports_csv(tmp_path):
    """Test 12: finalize_threat_registry should calculate burdens, gene lists, MDR status, and plasmid annotations."""

    classification_df = pd.DataFrame(
        [
            {
                "#FILE": "ACC1",
                "Threat_Level": "super_hybrid",
                "Threat_Category": 3,
                "organism": "E coli",
                "NUM_FOUND_x": 2,
                "stx2A": "hit",
                "eae": "hit",
                "NUM_FOUND_y": 2,
                "blaNDM": "hit",
                "tetA": "hit",
            }
        ]
    )
    plasmid_path = tmp_path / "plasmid.tsv"
    pd.DataFrame(
        [{"#FILE": "/data/ACC1.fna", "NUM_FOUND": 2, "IncFIB": "hit", "IncFIA": "."}]
    ).to_csv(plasmid_path, sep="\t", index=False)
    output_path = tmp_path / "Genomic_Threat_Registry.csv"

    # Registry finalization should preserve the accession and add calculated feature summaries.
    result = module.finalize_threat_registry(
        classification_df,
        str(plasmid_path),
        str(output_path),
        _organism_config(),
    )

    row = result.iloc[0]
    assert row["accession"] == "ACC1"
    assert row["Virulence_Burden"] == 2
    assert row["High_Risk_Stx_Genes"] == "stx2A"
    assert row["High_Risk_Stx_Count"] == 1
    assert row["AMR_Burden"] == 2
    assert bool(row["Is_MDR"]) is True
    assert row["Last_Resort_AMR_Genes"] == "blaNDM"
    assert row["Standard_AMR_Genes"] == "tetA"
    assert row["Plasmid_Burden"] == 2
    assert row["All_Plasmid_Replicons"] == "IncFIB"
    assert output_path.exists()


@pytest.mark.edge_case
@pytest.mark.category("Threat registry")
def test_13_finalize_threat_registry_fills_missing_plasmid_merge_values(tmp_path):
    """Test 13: finalize_threat_registry should fill missing plasmid burden and replicon values after a left merge."""

    classification_df = pd.DataFrame(
        [
            {
                "#FILE": "ACC_NO_PLASMID",
                "Threat_Level": "baseline",
                "Threat_Category": 0,
                "organism": "E coli",
                "NUM_FOUND_x": 0,
                "stx2A": ".",
                "NUM_FOUND_y": 0,
                "blaNDM": ".",
            }
        ]
    )
    plasmid_path = tmp_path / "plasmid.tsv"
    pd.DataFrame(
        [{"#FILE": "/data/OTHER.fna", "NUM_FOUND": 1, "IncFIB": "hit"}]
    ).to_csv(plasmid_path, sep="\t", index=False)

    # A classification row with no plasmid summary match should still be exported cleanly.
    result = module.finalize_threat_registry(
        classification_df,
        str(plasmid_path),
        str(tmp_path / "registry.csv"),
        _organism_config(),
    )

    row = result.iloc[0]
    assert row["Plasmid_Burden"] == 0
    assert row["All_Plasmid_Replicons"] == "None"


@pytest.mark.positive
@pytest.mark.category("Statistics")
def test_14_run_statistical_analysis_writes_statistics_and_boxplot(tmp_path):
    """Test 14: run_statistical_analysis should export grouped statistics and a burden boxplot."""

    registry_path = tmp_path / "registry.csv"
    pd.DataFrame(_registry_rows()).to_csv(registry_path, index=False)

    # The statistical helper writes both a CSV table and a PNG visualization.
    module.run_statistical_analysis(str(registry_path), str(tmp_path))

    assert (tmp_path / "Threat_Category_Basic_Statistics.csv").exists()
    assert (tmp_path / "Threat_Category_Burden_Boxplots.png").exists()


@pytest.mark.edge_case
@pytest.mark.category("Reservoir selection")
def test_15_select_top_genomes_none_returns_empty_dataframe():
    """Test 15: select_top_genomes should return an empty DataFrame for selection NONE."""

    category_df = pd.DataFrame(_registry_rows())

    # NONE is the explicit opt-out mode for a risk category.
    result = module.select_top_genomes(category_df, 3, {"selection": "NONE"})

    assert result.empty


@pytest.mark.positive
@pytest.mark.category("Reservoir selection")
def test_16_select_top_genomes_all_returns_every_row():
    """Test 16: select_top_genomes should return all rows for selection ALL."""

    category_df = pd.DataFrame(_registry_rows()[:2])

    # ALL bypasses ranking and should preserve the category frame size.
    result = module.select_top_genomes(category_df, 2, {"selection": "ALL"})

    assert len(result) == 2
    pd.testing.assert_frame_equal(result.reset_index(drop=True), category_df.reset_index(drop=True))


@pytest.mark.positive
@pytest.mark.category("Reservoir selection")
def test_17_select_top_genomes_category_three_ranks_by_amr_then_virulence():
    """Test 17: select_top_genomes should rank Category 3 rows by last-resort AMR, AMR burden, stx, and virulence."""

    category_df = pd.DataFrame(
        [
            {"accession": "low", "Last_Resort_AMR_Count": 1, "AMR_Burden": 5, "has_stx": True, "Virulence_Burden": 9},
            {"accession": "top", "Last_Resort_AMR_Count": 3, "AMR_Burden": 1, "has_stx": False, "Virulence_Burden": 1},
            {"accession": "middle", "Last_Resort_AMR_Count": 2, "AMR_Burden": 7, "has_stx": True, "Virulence_Burden": 4},
        ]
    )

    # Last_Resort_AMR_Count is the first sort key for Category 3.
    result = module.select_top_genomes(category_df, 3, {"selection": "TOP", "top_n": 2})

    assert list(result["accession"]) == ["top", "middle"]


@pytest.mark.positive
@pytest.mark.category("Reservoir selection")
def test_18_select_top_genomes_category_two_combines_amr_and_virulence_rankings_without_duplicates():
    """Test 18: select_top_genomes should combine Category 2 top AMR and top virulence picks and drop duplicates."""

    category_df = pd.DataFrame(
        [
            {"accession": "same", "Last_Resort_AMR_Count": 5, "AMR_Burden": 5, "has_stx": True, "Virulence_Burden": 5},
            {"accession": "amr_only", "Last_Resort_AMR_Count": 4, "AMR_Burden": 4, "has_stx": False, "Virulence_Burden": 1},
            {"accession": "vir_only", "Last_Resort_AMR_Count": 0, "AMR_Burden": 1, "has_stx": True, "Virulence_Burden": 4},
        ]
    )

    # The strongest row is selected by both strategies but should appear only once.
    result = module.select_top_genomes(
        category_df,
        2,
        {"selection": "TOP", "top_amr": 2, "top_virulence": 2},
    )

    assert list(result["accession"]) == ["same", "amr_only", "vir_only"]


@pytest.mark.positive
@pytest.mark.category("Reservoir selection")
def test_19_select_top_genomes_category_one_and_zero_use_their_specific_sort_orders():
    """Test 19: select_top_genomes should apply the Category 1 and Category 0 sorting rules."""

    category_df = pd.DataFrame(
        [
            {"accession": "a", "Virulence_Burden": 1, "has_stx": False, "AMR_Burden": 9, "Plasmid_Burden": 0},
            {"accession": "b", "Virulence_Burden": 3, "has_stx": False, "AMR_Burden": 1, "Plasmid_Burden": 0},
            {"accession": "c", "Virulence_Burden": 2, "has_stx": True, "AMR_Burden": 2, "Plasmid_Burden": 5},
        ]
    )

    # Category 1 prioritizes virulence burden; Category 0 prioritizes AMR burden.
    category_one = module.select_top_genomes(category_df, 1, {"selection": "TOP", "top_n": 1})
    category_zero = module.select_top_genomes(category_df, 0, {"selection": "TOP", "top_n": 1})

    assert category_one.iloc[0]["accession"] == "b"
    assert category_zero.iloc[0]["accession"] == "a"


@pytest.mark.negative
@pytest.mark.category("Reservoir selection")
def test_20_select_top_genomes_rejects_unsupported_selection_mode():
    """Test 20: select_top_genomes should raise ValueError for unsupported selection modes."""

    category_df = pd.DataFrame(_registry_rows())

    # Unknown selection values should fail loudly so config typos are visible.
    with pytest.raises(ValueError, match="Unsupported selection"):
        module.select_top_genomes(category_df, 3, {"selection": "SOMETHING_ELSE"})


@pytest.mark.negative
@pytest.mark.category("Reservoir selection")
def test_21_select_top_genomes_validates_required_top_configuration():
    """Test 21: select_top_genomes should validate required TOP keys for each category."""

    category_df = pd.DataFrame(_registry_rows())

    # Category 2 needs top_amr and/or top_virulence, while other categories need top_n.
    with pytest.raises(ValueError, match="top_amr"):
        module.select_top_genomes(category_df, 2, {"selection": "TOP"})
    with pytest.raises(ValueError, match="top_n"):
        module.select_top_genomes(category_df, 3, {"selection": "TOP"})


@pytest.mark.positive
@pytest.mark.category("Reservoir selection")
def test_22_analyze_high_risk_reservoir_writes_selected_registry(tmp_path):
    """Test 22: analyze_high_risk_reservoir should select configured categories and write the output CSV."""

    threat_csv = tmp_path / "registry.csv"
    output_csv = tmp_path / "Selected_Genomic_Threat_Registry.csv"
    pd.DataFrame(_registry_rows()).to_csv(threat_csv, index=False)
    config = {
        "risk_category": {
            "3": {"selection": "TOP", "top_n": 1},
            "2": {"selection": "TOP", "top_amr": 1, "top_virulence": 1},
            "1": {"selection": "NONE"},
            "0": {"selection": "ALL"},
        }
    }

    # The selected output should include category 3, category 2, and all category 0 rows.
    module.analyze_high_risk_reservoir(str(threat_csv), str(output_csv), config)

    selected = pd.read_csv(output_csv)
    assert set(selected["Threat_Category"]) == {0, 2, 3}
    assert "has_stx" in selected.columns


@pytest.mark.negative
@pytest.mark.category("Reservoir selection")
def test_23_analyze_high_risk_reservoir_raises_when_configuration_selects_no_genomes(tmp_path):
    """Test 23: analyze_high_risk_reservoir should raise ValueError when every category is configured as NONE."""

    threat_csv = tmp_path / "registry.csv"
    pd.DataFrame(_registry_rows()).to_csv(threat_csv, index=False)
    config = {"risk_category": {str(i): {"selection": "NONE"} for i in range(4)}}

    # A completely empty selected reservoir is a configuration error.
    with pytest.raises(ValueError, match="No genomes selected"):
        module.analyze_high_risk_reservoir(str(threat_csv), str(tmp_path / "selected.csv"), config)


@pytest.mark.positive
@pytest.mark.category("Scatter plot")
def test_24_generate_scatterplot_selected_category_accepts_integer_category_and_writes_png(tmp_path):
    """Test 24: generate_scatterplot_selected_category should accept an integer category and write a scatterplot."""

    registry_path = tmp_path / "registry.csv"
    pd.DataFrame(_registry_rows()).to_csv(registry_path, index=False)
    config = {"scatterplot": {"categories": 2}}

    # Integer config should be normalized to a one-item category list.
    module.generate_scatterplot_selected_category(str(registry_path), config, str(tmp_path))

    assert (tmp_path / "Category_2_Scatterplot.png").exists()


@pytest.mark.edge_case
@pytest.mark.category("Scatter plot")
def test_25_generate_scatterplot_selected_category_skips_invalid_category_type(tmp_path, capsys):
    """Test 25: generate_scatterplot_selected_category should skip when categories is neither int nor list."""

    registry_path = tmp_path / "registry.csv"
    pd.DataFrame(_registry_rows()).to_csv(registry_path, index=False)
    config = {"scatterplot": {"categories": "2"}}

    # Invalid config types should be reported without creating a plot.
    module.generate_scatterplot_selected_category(str(registry_path), config, str(tmp_path))

    assert "must be an integer or a list" in capsys.readouterr().out
    assert not list(tmp_path.glob("Category_*_Scatterplot.png"))


@pytest.mark.positive
@pytest.mark.category("Stacked bar")
def test_26_generate_high_risk_stacked_bar_writes_png_for_last_resort_genes(tmp_path):
    """Test 26: generate_high_risk_stacked_bar should create a stacked AMR gene profile PNG."""

    selected_csv = tmp_path / "selected.csv"
    pd.DataFrame(_registry_rows()[:2]).to_csv(selected_csv, index=False)

    # Rows with comma-separated last-resort genes should produce a non-empty chart.
    module.generate_high_risk_stacked_bar(str(selected_csv), str(tmp_path))

    assert (tmp_path / "High_Risk_Stacked_Barplot.png").exists()


@pytest.mark.edge_case
@pytest.mark.category("Stacked bar")
def test_27_generate_high_risk_stacked_bar_skips_when_no_last_resort_genes_exist(tmp_path, capsys):
    """Test 27: generate_high_risk_stacked_bar should return without writing a plot when no AMR genes are present."""

    selected_csv = tmp_path / "selected.csv"
    rows = [_registry_rows()[2]]
    pd.DataFrame(rows).to_csv(selected_csv, index=False)

    # "None" last-resort genes should trigger the safe no-data path.
    module.generate_high_risk_stacked_bar(str(selected_csv), str(tmp_path))

    assert "No Last Resort Genes found" in capsys.readouterr().out
    assert not (tmp_path / "High_Risk_Stacked_Barplot.png").exists()


@pytest.mark.positive
@pytest.mark.category("Mobilome matrix")
def test_28_build_mobilome_matrix_from_registry_writes_heatmap_for_matching_features(tmp_path):
    """Test 28: build_mobilome_matrix_from_registry should write a heatmap when AMR and plasmid prefixes match."""

    selected_csv = tmp_path / "selected.csv"
    pd.DataFrame(_registry_rows()[:2]).to_csv(selected_csv, index=False)
    config = {
        "global_rules": {
            "amr_prefixes": ["bla"],
            "plasmid_prefixes": ["Inc"],
        },
        "mobilome_heatmap": {"top_n": 5},
    }

    # Matching AMR and plasmid features should be encoded into Global_Mobilome.png.
    module.build_mobilome_matrix_from_registry(str(selected_csv), config, str(tmp_path))

    assert (tmp_path / "Global_Mobilome.png").exists()


@pytest.mark.edge_case
@pytest.mark.category("Mobilome matrix")
def test_29_build_mobilome_matrix_from_registry_skips_when_no_features_match(tmp_path, capsys):
    """Test 29: build_mobilome_matrix_from_registry should skip when no AMR or plasmid features pass prefix filters."""

    selected_csv = tmp_path / "selected.csv"
    pd.DataFrame(_registry_rows()[:1]).to_csv(selected_csv, index=False)
    config = {
        "global_rules": {
            "amr_prefixes": ["xyz"],
            "plasmid_prefixes": ["nope"],
        }
    }

    # No matching prefixes should produce a clear message and no PNG.
    module.build_mobilome_matrix_from_registry(str(selected_csv), config, str(tmp_path))

    assert "No AMR or plasmid features matched" in capsys.readouterr().out
    assert not (tmp_path / "Global_Mobilome.png").exists()


@pytest.mark.contract
@pytest.mark.category("Main")
def test_30_main_orchestrates_threat_classification_pipeline(monkeypatch, tmp_path):
    """Test 30: main should call classification, registry finalization, analysis, selection, and visualization steps."""

    calls = []
    args = SimpleNamespace(
        config="config.json",
        organism="E coli",
        virulence="virulence.tsv",
        amr="amr.tsv",
        plasmid="plasmid.tsv",
        outdir=str(tmp_path),
    )
    organism_config = _organism_config()
    config = {
        "risk_category": {},
        "scatterplot": {"categories": [2, 3]},
        "global_rules": {"amr_prefixes": ["bla"], "plasmid_prefixes": ["Inc"]},
    }
    classification_df = pd.DataFrame({"#FILE": ["ACC1"], "Threat_Level": ["baseline"]})

    # Patch every heavy phase so this test verifies wiring and output path construction.
    monkeypatch.setattr(module, "parse_arguments", lambda: args)
    monkeypatch.setattr(
        module,
        "load_config",
        lambda config_path, organism: calls.append(("load_config", config_path, organism))
        or (organism_config, config),
    )
    monkeypatch.setattr(
        module,
        "classify_genomes",
        lambda virulence, amr, org_config, organism: calls.append(
            ("classify", virulence, amr, organism)
        )
        or classification_df,
    )
    monkeypatch.setattr(
        module,
        "visualize_threat_distribution",
        lambda df, outdir: calls.append(("threat_plots", len(df), outdir)),
    )
    monkeypatch.setattr(
        module,
        "finalize_threat_registry",
        lambda df, plasmid, registry_path, org_config: calls.append(
            ("finalize", plasmid, registry_path)
        ),
    )
    monkeypatch.setattr(
        module,
        "run_statistical_analysis",
        lambda registry_path, outdir: calls.append(("stats", registry_path, outdir)),
    )
    monkeypatch.setattr(
        module,
        "analyze_high_risk_reservoir",
        lambda registry_path, selected_path, cfg: calls.append(
            ("reservoir", registry_path, selected_path)
        ),
    )
    monkeypatch.setattr(
        module,
        "generate_scatterplot_selected_category",
        lambda registry_path, cfg, outdir: calls.append(("scatter", registry_path, outdir)),
    )
    monkeypatch.setattr(
        module,
        "generate_high_risk_stacked_bar",
        lambda selected_path, outdir: calls.append(("stacked", selected_path, outdir)),
    )
    monkeypatch.setattr(
        module,
        "build_mobilome_matrix_from_registry",
        lambda selected_path, cfg, outdir: calls.append(("mobilome", selected_path, outdir)),
    )

    module.main()

    registry_path = str(tmp_path / "Genomic_Threat_Registry.csv")
    selected_path = str(tmp_path / "Selected_Genomic_Threat_Registry.csv")
    assert calls == [
        ("load_config", "config.json", "E coli"),
        ("classify", "virulence.tsv", "amr.tsv", "E coli"),
        ("threat_plots", 1, str(tmp_path)),
        ("finalize", "plasmid.tsv", registry_path),
        ("stats", registry_path, str(tmp_path)),
        ("reservoir", registry_path, selected_path),
        ("scatter", registry_path, str(tmp_path)),
        ("stacked", selected_path, str(tmp_path)),
        ("mobilome", selected_path, str(tmp_path)),
    ]
