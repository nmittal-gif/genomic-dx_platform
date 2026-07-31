"""Unit tests for feature_risk/src/genomic_convergence.py.

The tests cover configuration loading, NCBI gene extraction contracts,
safe file loading, biomarker matching, convergence summary integration,
figure generation, biomarker recommendation output, and main orchestration.
Each test function is numbered from 1 for review-sheet traceability.
"""

import json
from types import SimpleNamespace

import pandas as pd
import pytest

from conftest import load_pipeline_module


module = load_pipeline_module(
    "feature_risk/src/genomic_convergence.py",
    "feature_risk_genomic_convergence",
)


@pytest.mark.positive
@pytest.mark.category("CLI parsing")
def test_01_parse_args_reads_all_required_cli_values(monkeypatch):
    """Test 1: parse_args should read all required convergence CLI arguments and the optional chunksize."""

    # Simulate a complete command line so argparse can be tested without a shell process.
    monkeypatch.setattr(
        "sys.argv",
        [
            "genomic_convergence.py",
            "--hr_metadata",
            "risk.csv",
            "--mob",
            "mob_dir",
            "--out",
            "out_dir",
            "--organism",
            "E coli",
            "--config_json",
            "config.json",
            "--abricate",
            "abricate_dir",
            "--chunksize",
            "25",
            "--email",
            "user@example.com",
        ],
    )

    args = module.parse_args()

    assert args.hr_metadata == "risk.csv"
    assert args.mob == "mob_dir"
    assert args.out == "out_dir"
    assert args.organism == "E coli"
    assert args.config_json == "config.json"
    assert args.abricate == "abricate_dir"
    assert args.chunksize == 25
    assert args.email == "user@example.com"


@pytest.mark.positive
@pytest.mark.category("Config")
def test_02_load_config_returns_full_config_and_organism_rules(tmp_path):
    """Test 2: load_config should return both the full JSON config and the requested organism block."""

    config_path = tmp_path / "feature_risk_config.json"
    config = {"organisms": {"E coli": {"mdr_threshold": 2}}, "mobilome_genes": {}}
    config_path.write_text(json.dumps(config), encoding="utf-8")

    # The organism-specific block should be pulled from config["organisms"].
    full_config, organism_config = module.load_config(str(config_path), "E coli")

    assert full_config == config
    assert organism_config == {"mdr_threshold": 2}


@pytest.mark.negative
@pytest.mark.category("Config")
def test_03_load_config_raises_for_unknown_organism(tmp_path):
    """Test 3: load_config should raise ValueError when the requested organism is absent."""

    config_path = tmp_path / "feature_risk_config.json"
    config_path.write_text(json.dumps({"organisms": {"E coli": {}}}), encoding="utf-8")

    # Unknown organism names are configuration errors and should not fall back silently.
    with pytest.raises(ValueError, match="Organism 'Salmonella' not found"):
        module.load_config(str(config_path), "Salmonella")


@pytest.mark.contract
@pytest.mark.category("NCBI fetch")
def test_04_fetch_contig_genes_batch_extracts_only_cds_features(monkeypatch):
    """Test 4: fetch_contig_genes_batch should map CDS features to the stable NCBI gene schema."""

    class FakeHandle:
        """Small stand-in for the Entrez response handle."""

        def __init__(self):
            self.closed = False

        def close(self):
            self.closed = True

    class FakeFeature:
        """Minimal Biopython feature shape needed by the implementation."""

        def __init__(self, feature_type, qualifiers):
            self.type = feature_type
            self.qualifiers = qualifiers

    class FakeRecord:
        """Minimal Biopython record shape needed by SeqIO.parse."""

        def __init__(self):
            self.id = "contig_1"
            self.features = [
                FakeFeature(
                    "CDS",
                    {
                        "gene": ["stx2A"],
                        "locus_tag": ["LT001"],
                        "product": ["Shiga toxin subunit"],
                    },
                ),
                FakeFeature("misc_feature", {"gene": ["ignored"]}),
                FakeFeature("CDS", {}),
            ]

    fake_handle = FakeHandle()
    efetch_calls = []

    def fake_efetch(**kwargs):
        efetch_calls.append(kwargs)
        return fake_handle

    def fake_parse(handle, file_format):
        assert handle is fake_handle
        assert file_format == "genbank"
        yield FakeRecord()

    # Patch external NCBI/Biopython calls so the test is deterministic and offline.
    monkeypatch.setattr(module.Entrez, "efetch", fake_efetch)
    monkeypatch.setattr(module.SeqIO, "parse", fake_parse)

    rows = module.fetch_contig_genes_batch([("contig_1", "ACC1")])

    assert efetch_calls[0]["id"] == "contig_1"
    assert fake_handle.closed is True
    assert rows == [
        {
            "Accession": "ACC1",
            "Replicon_ID": "contig_1",
            "Gene": "stx2A",
            "Locus_Tag": "LT001",
            "Product": "Shiga toxin subunit",
        },
        {
            "Accession": "ACC1",
            "Replicon_ID": "contig_1",
            "Gene": "-",
            "Locus_Tag": "-",
            "Product": "-",
        },
    ]


@pytest.mark.negative
@pytest.mark.category("NCBI fetch")
def test_05_fetch_contig_genes_batch_returns_empty_list_on_entrez_failure(monkeypatch):
    """Test 5: fetch_contig_genes_batch should return an empty list when the NCBI request fails."""

    def fake_efetch(**kwargs):
        raise RuntimeError("network disabled")

    # The implementation catches fetch exceptions and reports an empty result batch.
    monkeypatch.setattr(module.Entrez, "efetch", fake_efetch)

    rows = module.fetch_contig_genes_batch([("contig_1", "ACC1")])

    assert rows == []


@pytest.mark.contract
@pytest.mark.category("NCBI output")
def test_06_write_empty_ncbi_gene_file_creates_stable_schema(tmp_path):
    """Test 6: write_empty_ncbi_gene_file should create an empty CSV with the expected NCBI columns."""

    output_file = tmp_path / "NCBI_GenBank_Genes.csv"

    # Downstream convergence summary code depends on these exact headers.
    module.write_empty_ncbi_gene_file(output_file)

    result = pd.read_csv(output_file)
    assert list(result.columns) == module.NCBI_GENE_COLUMNS
    assert result.empty


@pytest.mark.edge_case
@pytest.mark.category("NCBI extraction")
def test_07_extract_ncbi_genes_writes_empty_file_when_no_mob_reports_exist(tmp_path):
    """Test 7: extract_ncbi_genes should write an empty gene CSV when no MOB-suite reports are present."""

    metadata_path = tmp_path / "risk.csv"
    pd.DataFrame([{"accession": "ACC1"}]).to_csv(metadata_path, index=False)
    mob_dir = tmp_path / "mob"
    out_dir = tmp_path / "out"

    # No mob_ACC1/contig_report.txt means there are no contigs to fetch.
    output_path = module.extract_ncbi_genes(
        str(metadata_path),
        str(mob_dir),
        "user@example.com",
        str(out_dir),
    )

    result = pd.read_csv(output_path)
    assert list(result.columns) == module.NCBI_GENE_COLUMNS
    assert result.empty


@pytest.mark.contract
@pytest.mark.category("NCBI extraction")
def test_08_extract_ncbi_genes_deduplicates_contig_accession_pairs(monkeypatch, tmp_path):
    """Test 8: extract_ncbi_genes should fetch each contig/accession pair only once and write returned rows."""

    metadata_path = tmp_path / "risk.csv"
    pd.DataFrame([{"accession": "ACC1"}]).to_csv(metadata_path, index=False)
    report_dir = tmp_path / "mob" / "mob_ACC1"
    report_dir.mkdir(parents=True)
    pd.DataFrame(
        [
            {"contig_id": "contigA full description"},
            {"contig_id": "contigA duplicate description"},
            {"contig_id": "contigB"},
        ]
    ).to_csv(report_dir / "contig_report.txt", sep="\t", index=False)
    captured_batches = []

    def fake_fetch(batch):
        captured_batches.append(batch)
        return [
            {
                "Accession": accession,
                "Replicon_ID": contig,
                "Gene": f"gene_{contig}",
                "Locus_Tag": "-",
                "Product": "mock product",
            }
            for contig, accession in batch
        ]

    # Fetching is mocked so the function can exercise threading and CSV output offline.
    monkeypatch.setattr(module, "fetch_contig_genes_batch", fake_fetch)

    output_path = module.extract_ncbi_genes(
        str(metadata_path),
        str(tmp_path / "mob"),
        "user@example.com",
        str(tmp_path / "out"),
    )

    result = pd.read_csv(output_path)
    assert captured_batches == [[("contigA", "ACC1"), ("contigB", "ACC1")]]
    assert set(result["Replicon_ID"]) == {"contigA", "contigB"}


@pytest.mark.edge_case
@pytest.mark.category("Safe loading")
def test_09_safe_load_df_returns_empty_for_missing_or_unreadable_files(tmp_path):
    """Test 9: safe_load_df should return an empty DataFrame for missing paths and read errors."""

    malformed = tmp_path / "malformed.csv"
    malformed.write_text("a,b\n1,2\n", encoding="utf-8")

    # Missing files and pandas usecols errors should both become safe empty frames.
    missing_df = module.safe_load_df(tmp_path / "missing.csv")
    unreadable_df = module.safe_load_df(malformed, usecols=["not_present"])

    assert missing_df.empty
    assert unreadable_df.empty


@pytest.mark.contract
@pytest.mark.category("Empty summary")
def test_10_write_empty_convergence_summary_creates_dynamic_schema(tmp_path):
    """Test 10: write_empty_convergence_summary should write base columns plus configured biomarker columns."""

    biomarker_rules = {"Conjugation_Genes": {}, "Replication_Genes": {}}

    # Empty summaries still need the exact downstream schema.
    result = module.write_empty_convergence_summary(str(tmp_path), biomarker_rules)

    csv_result = pd.read_csv(tmp_path / "Genomic_Convergence_Summary.csv")
    expected_columns = module.SUMMARY_BASE_COLUMNS + ["Conjugation_Genes", "Replication_Genes"]
    assert list(result.columns) == expected_columns
    assert list(csv_result.columns) == expected_columns
    assert result.empty


@pytest.mark.edge_case
@pytest.mark.category("Accession normalization")
def test_11_normalize_accession_from_file_handles_paths_extensions_and_empty_values():
    """Test 11: normalize_accession_from_file should strip FASTA extensions and return None for empty values."""

    # Common FASTA extensions should normalize regardless of case.
    assert module.normalize_accession_from_file("/tmp/GCA_000001.fna") == "GCA_000001"
    assert module.normalize_accession_from_file("/tmp/GCA_000002.FASTA") == "GCA_000002"
    assert module.normalize_accession_from_file(pd.NA) is None
    assert module.normalize_accession_from_file("") is None


@pytest.mark.positive
@pytest.mark.category("Scoped gene hits")
def test_12_scoped_gene_hits_keep_accessions_separate_with_wildcard_fallback():
    """Test 12: add_scoped_gene_hit and get_scoped_gene_hits should isolate accessions and include wildcard hits."""

    gene_map = {}
    module.add_scoped_gene_hit(gene_map, "ASM_A", "contig_1", "stx2A")
    module.add_scoped_gene_hit(gene_map, "ASM_B", "contig_1", "stx2D")
    module.add_scoped_gene_hit(gene_map, None, "contig_1", "legacy_gene")

    # ASM_A sees its own hit plus legacy wildcard, but not ASM_B-specific hits.
    assert module.get_scoped_gene_hits(gene_map, "ASM_A", "contig_1") == {
        "stx2A",
        "legacy_gene",
    }
    assert module.get_scoped_gene_hits(gene_map, "ASM_B", "contig_1") == {
        "stx2D",
        "legacy_gene",
    }


@pytest.mark.contract
@pytest.mark.category("Biomarker rules")
def test_13_compile_biomarker_rules_filters_blank_rules_and_matches_expected_patterns():
    """Test 13: compile_biomarker_rules should ignore blank values and build product, prefix, and exact regexes."""

    rules = {
        "Conjugation_Genes": {
            "product_keywords": ["conjugation", ""],
            "gene_prefixes": ["tra", " "],
            "exact_matches": ["oriT"],
        },
        "Empty_Rule": {"product_keywords": [], "gene_prefixes": [], "exact_matches": []},
    }

    # The compiled regexes should match lower-case cleaned text and leave empty rules as None.
    compiled = module.compile_biomarker_rules(rules)

    assert compiled["Conjugation_Genes"]["product"].search("type iv conjugation protein")
    assert compiled["Conjugation_Genes"]["prefix"].search("traa")
    assert compiled["Conjugation_Genes"]["exact"].search("orit")
    assert compiled["Conjugation_Genes"]["exact"].search("orit_extra") is None
    assert compiled["Empty_Rule"] == {"product": None, "prefix": None, "exact": None}


@pytest.mark.edge_case
@pytest.mark.category("String cleanup")
def test_14_deduplicate_comma_string_preserves_order_and_handles_placeholders():
    """Test 14: deduplicate_comma_string should remove duplicate values while preserving first-seen order."""

    # Placeholder values should be discarded and all-empty inputs should collapse to "-".
    assert module.deduplicate_comma_string("IncFIB, IncFIA,IncFIB,-,nan,None") == "IncFIB,IncFIA"
    assert module.deduplicate_comma_string("-") == "-"
    assert module.deduplicate_comma_string(pd.NA) == "-"


@pytest.mark.contract
@pytest.mark.category("Summary schema")
def test_15_summary_columns_appends_dynamic_biomarker_keys_to_base_schema():
    """Test 15: summary_columns should append configured biomarker names after the fixed base columns."""

    biomarker_rules = {"Conjugation_Genes": {}, "Replication_Genes": {}}

    # Column order is part of the CSV contract consumed by downstream modules.
    columns = module.summary_columns(biomarker_rules)

    assert columns[: len(module.SUMMARY_BASE_COLUMNS)] == module.SUMMARY_BASE_COLUMNS
    assert columns[-2:] == ["Conjugation_Genes", "Replication_Genes"]


@pytest.mark.positive
@pytest.mark.category("Convergence summary")
def test_16_generate_genomic_convergence_summary_merges_mob_abricate_and_ncbi_inputs(tmp_path):
    """Test 16: generate_genomic_convergence_summary should merge MOB, ABRicate, and NCBI biomarkers by accession/contig."""

    metadata_path = tmp_path / "risk.csv"
    pd.DataFrame([{"accession": "ACC1", "Threat_Category": 3}]).to_csv(metadata_path, index=False)
    ncbi_path = tmp_path / "NCBI_GenBank_Genes.csv"
    pd.DataFrame(
        [
            {
                "Accession": "ACC1",
                "Replicon_ID": "contigA",
                "Gene": "traA",
                "Product": "conjugation protein",
            },
            {
                "Accession": "ACC1",
                "Replicon_ID": "contigA",
                "Gene": "repB",
                "Product": "replication initiator",
            },
            {
                "Accession": "ACC1",
                "Replicon_ID": "contigB",
                "Gene": "hipA",
                "Product": "toxin-antitoxin protein",
            },
        ]
    ).to_csv(ncbi_path, index=False)

    abricate_dir = tmp_path / "abricate"
    abricate_dir.mkdir()
    pd.DataFrame(
        [{"#FILE": "/input/ACC1.fna", "SEQUENCE": "contigA description", "GENE": "stx2A"}]
    ).to_csv(abricate_dir / "virulence_results.tsv", sep="\t", index=False)
    pd.DataFrame(
        [{"#FILE": "/input/ACC1.fna", "SEQUENCE": "contigB description", "GENE": "blaNDM_1"}]
    ).to_csv(abricate_dir / "amr_results.tsv", sep="\t", index=False)

    mob_accession_dir = tmp_path / "mob" / "mob_ACC1"
    mob_accession_dir.mkdir(parents=True)
    pd.DataFrame(
        [
            {
                "contig_id": "contigA description",
                "molecule_type": "chromosome",
                "primary_cluster_id": "chrom_cluster",
                "rep_type(s)": "-",
                "relaxase_type(s)": "-",
                "mpf_type": "MPF_T,MPF_T,MPF_F",
            },
            {
                "contig_id": "contigB",
                "molecule_type": "plasmid",
                "primary_cluster_id": "plasmid_cluster",
                "rep_type(s)": "IncFIB,IncFIA",
                "relaxase_type(s)": "MOBP",
                "mpf_type": "MPF_T",
            },
        ]
    ).to_csv(mob_accession_dir / "contig_report.txt", sep="\t", index=False)
    pd.DataFrame(
        [{"sample_id": "sample:plasmid_cluster", "predicted_mobility": "conjugative"}]
    ).to_csv(mob_accession_dir / "mobtyper_results.txt", sep="\t", index=False)
    pd.DataFrame([{"contig_id": "contigB", "mge_type": "IS26"}]).to_csv(
        mob_accession_dir / "mge.report.txt",
        sep="\t",
        index=False,
    )
    config_json = {
        "mobilome_genes": {
            "Conjugation_Genes": {
                "gene_prefixes": ["tra"],
                "product_keywords": [],
                "exact_matches": [],
            },
            "Replication_Genes": {
                "gene_prefixes": [],
                "product_keywords": ["replication"],
                "exact_matches": [],
            },
            "Toxin_Antitoxin_Genes": {
                "gene_prefixes": [],
                "product_keywords": [],
                "exact_matches": ["hipA"],
            },
        }
    }
    organism_config = {
        "virulence_genes": {"high_risk": ["stx2"]},
        "amr_genes": {"last_resort": ["blaNDM"]},
    }

    # The integration should produce one row per MOB contig and enrich matching annotations.
    result = module.generate_genomic_convergence_summary(
        str(metadata_path),
        str(tmp_path / "mob"),
        str(ncbi_path),
        str(tmp_path / "out"),
        config_json,
        "E coli",
        organism_config,
        str(abricate_dir),
        chunksize=2,
    )

    by_contig = result.set_index("Contig_id")
    assert list(result.columns) == module.summary_columns(config_json["mobilome_genes"])
    assert by_contig.loc["contigA", "High_Risk_Stx_Genes"] == "stx2A"
    assert by_contig.loc["contigA", "Mpf_type"] == "MPF_T,MPF_F"
    assert by_contig.loc["contigA", "Conjugation_Genes"] == "traA"
    assert by_contig.loc["contigA", "Replication_Genes"] == "repB"
    assert by_contig.loc["contigB", "Last_Resort_AMR_Genes"] == "blaNDM_1"
    assert by_contig.loc["contigB", "Predicted_mobility"] == "conjugative"
    assert by_contig.loc["contigB", "Mge_types"] == "IS26"
    assert by_contig.loc["contigB", "Toxin_Antitoxin_Genes"] == "hipA"
    assert (tmp_path / "out" / "Genomic_Convergence_Summary.csv").exists()


@pytest.mark.negative
@pytest.mark.category("Convergence summary")
def test_17_generate_genomic_convergence_summary_exits_for_missing_metadata(tmp_path):
    """Test 17: generate_genomic_convergence_summary should exit when the metadata file cannot be read."""

    ncbi_path = tmp_path / "NCBI_GenBank_Genes.csv"
    pd.DataFrame(columns=["Accession", "Replicon_ID", "Gene", "Product"]).to_csv(ncbi_path, index=False)

    # A missing master threat classification file is treated as fatal pipeline input.
    with pytest.raises(SystemExit):
        module.generate_genomic_convergence_summary(
            str(tmp_path / "missing.csv"),
            str(tmp_path / "mob"),
            str(ncbi_path),
            str(tmp_path / "out"),
            {"mobilome_genes": {}},
            "E coli",
            {"virulence_genes": {"high_risk": []}, "amr_genes": {"last_resort": []}},
            str(tmp_path / "abricate"),
        )


@pytest.mark.negative
@pytest.mark.category("Convergence summary")
def test_18_generate_genomic_convergence_summary_exits_for_annotation_missing_required_columns(tmp_path):
    """Test 18: generate_genomic_convergence_summary should exit when the NCBI annotation CSV lacks required columns."""

    metadata_path = tmp_path / "risk.csv"
    pd.DataFrame([{"accession": "ACC1", "Threat_Category": 2}]).to_csv(metadata_path, index=False)
    bad_ncbi_path = tmp_path / "bad_ncbi.csv"
    pd.DataFrame([{"Accession": "ACC1", "Gene": "traA"}]).to_csv(bad_ncbi_path, index=False)

    # Missing Replicon_ID/Product columns should fail before downstream merges happen.
    with pytest.raises(SystemExit):
        module.generate_genomic_convergence_summary(
            str(metadata_path),
            str(tmp_path / "mob"),
            str(bad_ncbi_path),
            str(tmp_path / "out"),
            {"mobilome_genes": {}},
            "E coli",
            {"virulence_genes": {"high_risk": []}, "amr_genes": {"last_resort": []}},
            str(tmp_path / "abricate"),
        )


@pytest.mark.edge_case
@pytest.mark.category("Convergence summary")
def test_19_generate_genomic_convergence_summary_returns_empty_schema_when_no_mob_rows_exist(tmp_path):
    """Test 19: generate_genomic_convergence_summary should return an empty schema when MOB contig rows are absent."""

    metadata_path = tmp_path / "risk.csv"
    pd.DataFrame([{"accession": "ACC1", "Threat_Category": 2}]).to_csv(metadata_path, index=False)
    ncbi_path = tmp_path / "NCBI_GenBank_Genes.csv"
    pd.DataFrame(columns=["Accession", "Replicon_ID", "Gene", "Product"]).to_csv(ncbi_path, index=False)
    config_json = {"mobilome_genes": {"Conjugation_Genes": {}}}
    organism_config = {
        "virulence_genes": {"high_risk": ["stx2"]},
        "amr_genes": {"last_resort": ["blaNDM"]},
    }

    # Valid metadata plus no MOB reports should generate an empty, well-shaped summary.
    result = module.generate_genomic_convergence_summary(
        str(metadata_path),
        str(tmp_path / "mob"),
        str(ncbi_path),
        str(tmp_path / "out"),
        config_json,
        "E coli",
        organism_config,
        str(tmp_path / "abricate"),
    )

    assert result.empty
    assert list(result.columns) == module.summary_columns(config_json["mobilome_genes"])
    assert (tmp_path / "out" / "Genomic_Convergence_Summary.csv").exists()


@pytest.mark.positive
@pytest.mark.category("AMR family")
def test_20_get_amr_family_collapses_known_last_resort_gene_names():
    """Test 20: get_amr_family should collapse known AMR alleles into configured family names."""

    # Family matching is case-insensitive and substring based.
    assert module.get_amr_family("blaCTX-M-15") == "blaCTX-M"
    assert module.get_amr_family("mcr-1") == "mcr"
    assert module.get_amr_family("blaNDM_5") == "blaNDM"
    assert module.get_amr_family("blaKPC_2") == "blaKPC"
    assert module.get_amr_family("blaOXA-48_like") == "blaOXA-48"
    assert module.get_amr_family("tetA") is None


@pytest.mark.edge_case
@pytest.mark.category("String cleanup")
def test_21_split_field_trims_commas_and_filters_empty_placeholder_values():
    """Test 21: split_field should return clean comma-separated values and ignore placeholder inputs."""

    # Missing or placeholder values should behave like an empty list.
    assert module.split_field(" a, b ,, c ") == ["a", "b", "c"]
    assert module.split_field("-") == []
    assert module.split_field("None") == []
    assert module.split_field(pd.NA) == []


@pytest.mark.characterization
@pytest.mark.category("Figures")
def test_22_generate_genomic_convergence_figure_writes_category_architecture_png(tmp_path):
    """Test 22: generate_genomic_convergence_figure should write a PNG for a representative category genome."""

    convergence_df = pd.DataFrame(
        [
            {
                "Accession": "ACC1",
                "Threat_Category": 3,
                "Contig_type": "chromosome",
                "Contig_id": "chrom1",
                "High_Risk_Stx_Genes": "stx2A",
                "Last_Resort_AMR_Genes": "-",
                "Predicted_mobility": "-",
                "Plasmid_type(rep)": "-",
                "Mpf_type": "-",
                "Relaxase_type": "-",
                "Mge_types": "-",
            },
            {
                "Accession": "ACC1",
                "Threat_Category": 3,
                "Contig_type": "plasmid",
                "Contig_id": "plas1",
                "High_Risk_Stx_Genes": "-",
                "Last_Resort_AMR_Genes": "blaNDM_1",
                "Predicted_mobility": "conjugative",
                "Plasmid_type(rep)": "IncFIB",
                "Mpf_type": "MPF_T",
                "Relaxase_type": "MOBP",
                "Mge_types": "IS26",
            },
        ]
    )

    # A category directory and accession-specific architecture file should be produced.
    module.generate_genomic_convergence_figure(convergence_df, str(tmp_path))

    expected_png = (
        tmp_path
        / "Category_3_Genomic_Convergence_Architecture"
        / "ACC1_Genomic_Convergence.png"
    )
    assert expected_png.exists()
    assert expected_png.stat().st_size > 0


@pytest.mark.positive
@pytest.mark.category("Biomarker selection")
def test_23_biomarker_selection_writes_high_risk_alignment_recommendations(tmp_path):
    """Test 23: biomarker_selection should summarize category 2/3 virulence, AMR, plasmid, and mobilome targets."""

    convergence_df = pd.DataFrame(
        [
            {
                "Threat_Category": 3,
                "Organism": "E coli",
                "High_Risk_Stx_Genes": "stx2A, stx2A",
                "Last_Resort_AMR_Genes": "blaNDM_1, blaCTX-M-15",
                "Plasmid_type(rep)": "IncFIB, IncFIB",
                "Conjugation_Genes": "traA",
                "Replication_Genes": "repB",
                "Segregation_Genes": "-",
                "Toxin_Antitoxin_Genes": "hipA",
            },
            {
                "Threat_Category": 2,
                "Organism": "E coli",
                "High_Risk_Stx_Genes": "stx2A",
                "Last_Resort_AMR_Genes": "blaNDM_5",
                "Plasmid_type(rep)": "IncFIA",
                "Conjugation_Genes": "traB",
                "Replication_Genes": "-",
                "Segregation_Genes": "parA",
                "Toxin_Antitoxin_Genes": "-",
            },
            {
                "Threat_Category": 1,
                "Organism": "E coli",
                "High_Risk_Stx_Genes": "ignored",
                "Last_Resort_AMR_Genes": "ignored",
                "Plasmid_type(rep)": "ignored",
                "Conjugation_Genes": "ignored",
                "Replication_Genes": "ignored",
                "Segregation_Genes": "ignored",
                "Toxin_Antitoxin_Genes": "ignored",
            },
        ]
    )
    config = {
        "mobilome_genes": {
            "Conjugation_Genes": {"gene_prefixes": ["tra"]},
            "Replication_Genes": {"gene_prefixes": ["rep"]},
            "Segregation_Genes": {"gene_prefixes": ["par"]},
            "Toxin_Antitoxin_Genes": {"gene_prefixes": ["hip"]},
        }
    }

    # Only categories 2 and 3 should contribute to the recommendation JSON.
    module.biomarker_selection(convergence_df, config, str(tmp_path))

    output_json = tmp_path / "alignment_target_recommendations.json"
    result = json.loads(output_json.read_text(encoding="utf-8"))
    ecoli = result["organisms"]["E coli"]
    assert ecoli["targets"]["stx2A"]["count"] == 2
    assert ecoli["targets"]["blaNDM"]["count"] == 2
    assert ecoli["targets"]["blaCTX-M"]["count"] == 1
    assert ecoli["plasmid_targets"] == {"IncFIB": 1, "IncFIA": 1}
    assert ecoli["mobilome_markers"]["conjugation"] == ["traA", "traB"]
    assert ecoli["mobilome_markers"]["replication"] == ["repB"]
    assert ecoli["mobilome_markers"]["segregation"] == ["parA"]
    assert ecoli["mobilome_markers"]["toxin_antitoxin"] == ["hipA"]


@pytest.mark.edge_case
@pytest.mark.category("Biomarker selection")
def test_24_biomarker_selection_writes_empty_organisms_when_no_category_two_or_three_rows_exist(tmp_path):
    """Test 24: biomarker_selection should still write JSON when no high-risk rows are present."""

    convergence_df = pd.DataFrame(
        [
            {
                "Threat_Category": 1,
                "Organism": "E coli",
                "High_Risk_Stx_Genes": "stx2A",
                "Last_Resort_AMR_Genes": "blaNDM_1",
            }
        ]
    )

    # The output file should exist even when the filtered dataframe is empty.
    module.biomarker_selection(convergence_df, {"mobilome_genes": {}}, str(tmp_path))

    result = json.loads((tmp_path / "alignment_target_recommendations.json").read_text(encoding="utf-8"))
    assert result == {"organisms": {}}


@pytest.mark.contract
@pytest.mark.category("Main")
def test_25_main_orchestrates_convergence_pipeline_steps(monkeypatch, tmp_path):
    """Test 25: main should call config loading, NCBI extraction, summary generation, figures, and biomarker selection."""

    calls = []
    args = SimpleNamespace(
        out=str(tmp_path),
        config_json="config.json",
        organism="E coli",
        hr_metadata="risk.csv",
        mob="mob_dir",
        email="user@example.com",
        abricate="abricate_dir",
        chunksize=10,
    )
    config_json = {"mobilome_genes": {}}
    organism_config = {"virulence_genes": {"high_risk": []}, "amr_genes": {"last_resort": []}}
    summary_df = pd.DataFrame({"Accession": ["ACC1"], "Threat_Category": [2]})

    # Patch each pipeline phase so the test verifies orchestration without external files or network.
    monkeypatch.setattr(module, "parse_args", lambda: args)
    monkeypatch.setattr(
        module,
        "load_config",
        lambda config_path, organism: calls.append(("load_config", config_path, organism))
        or (config_json, organism_config),
    )
    monkeypatch.setattr(
        module,
        "extract_ncbi_genes",
        lambda metadata, mob, email, out: calls.append(("extract_ncbi", metadata, mob, email, out))
        or "ncbi.csv",
    )
    monkeypatch.setattr(
        module,
        "generate_genomic_convergence_summary",
        lambda metadata, mob, ncbi, out, config, organism, org_config, abricate, chunksize: calls.append(
            ("summary", metadata, mob, ncbi, out, organism, abricate, chunksize)
        )
        or summary_df,
    )
    monkeypatch.setattr(
        module,
        "generate_genomic_convergence_figure",
        lambda df, out: calls.append(("figure", len(df), out)),
    )
    monkeypatch.setattr(
        module,
        "biomarker_selection",
        lambda df, config, out: calls.append(("biomarker", len(df), out)),
    )

    module.main()

    assert calls == [
        ("load_config", "config.json", "E coli"),
        ("extract_ncbi", "risk.csv", "mob_dir", "user@example.com", str(tmp_path)),
        ("summary", "risk.csv", "mob_dir", "ncbi.csv", str(tmp_path), "E coli", "abricate_dir", 10),
        ("figure", 1, str(tmp_path)),
        ("biomarker", 1, str(tmp_path)),
    ]
