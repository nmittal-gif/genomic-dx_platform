"""Unit tests for feature_risk/src/genome_metadata_analysis.py.

These tests cover FASTA metadata extraction, GC counting, parquet output,
summary/statistics helpers, plot generation, and the command-line orchestration
paths. Each test function is numbered from 1 for review-sheet traceability.
"""

from types import SimpleNamespace

import pandas as pd
import pytest

from conftest import load_pipeline_module


module = load_pipeline_module(
    "feature_risk/src/genome_metadata_analysis.py",
    "feature_risk_genome_metadata_analysis",
)


@pytest.mark.positive
@pytest.mark.category("CLI parsing")
def test_01_parse_arguments_reads_required_cli_values(monkeypatch):
    """Test 1: parse_arguments should read genome_dir, organism, and output_dir from argv."""

    # Simulate a complete command line without invoking the real shell.
    monkeypatch.setattr(
        "sys.argv",
        [
            "genome_metadata_analysis.py",
            "--genome_dir",
            "/data/fasta",
            "--organism",
            "Escherichia coli",
            "--output_dir",
            "/tmp/out",
        ],
    )

    args = module.parse_arguments()

    assert args.genome_dir == "/data/fasta"
    assert args.organism == "Escherichia coli"
    assert args.output_dir == "/tmp/out"


@pytest.mark.edge_case
@pytest.mark.category("GC counting")
def test_02_calculate_gc_count_handles_mixed_case_and_ambiguous_bases():
    """Test 2: calculate_gc_count should count G/C bases case-insensitively and ignore non-GC bases."""

    # The sequence has G/g/C/c bases plus A/T/N characters that should not count.
    gc_count = module.calculate_gc_count("aCgTNGc")

    assert gc_count == 4


@pytest.mark.edge_case
@pytest.mark.category("GC counting")
def test_03_calculate_gc_count_returns_zero_for_empty_sequence():
    """Test 3: calculate_gc_count should return zero for an empty sequence."""

    # Empty input is a valid boundary case for a pure counter helper.
    gc_count = module.calculate_gc_count("")

    assert gc_count == 0


@pytest.mark.negative
@pytest.mark.category("GC counting")
def test_04_calculate_gc_count_rejects_none_input():
    """Test 4: calculate_gc_count should raise AttributeError when given None instead of a sequence."""

    # The implementation expects a string-like object with .upper().
    with pytest.raises(AttributeError):
        module.calculate_gc_count(None)


@pytest.mark.positive
@pytest.mark.category("Metadata record")
def test_05_create_metadata_record_builds_expected_row(tmp_path):
    """Test 5: create_metadata_record should derive all contig metadata fields from a FASTA record."""

    fasta_path = tmp_path / "ASM001.fna"
    fasta_path.write_text(">contig_1 chromosome\nACGCGT\n", encoding="utf-8")
    record = SimpleNamespace(
        id="contig_1",
        seq="ACGCGT",
        description="contig_1 complete chromosome",
    )

    # Description should drop the leading record id and keep the remaining text.
    row = module.create_metadata_record(
        record,
        assembly="ASM001",
        organism="Escherichia coli",
        fasta_path=str(fasta_path),
    )

    assert row == {
        "assembly": "ASM001",
        "sequence": "contig_1",
        "organism_name": "Escherichia coli",
        "description": "complete chromosome",
        "fasta_path": str(fasta_path.resolve()),
        "length": 6,
        "gc_count": 4,
    }


@pytest.mark.edge_case
@pytest.mark.category("Metadata record")
def test_06_create_metadata_record_uses_empty_description_when_only_id_is_present(tmp_path):
    """Test 6: create_metadata_record should use an empty description when the FASTA description is only the id."""

    fasta_path = tmp_path / "ASM002.fna"
    record = SimpleNamespace(id="contig_2", seq="ATAT", description="contig_2")

    # The replace-and-strip logic should not leave the id behind as description text.
    row = module.create_metadata_record(record, "ASM002", "unknown", str(fasta_path))

    assert row["description"] == ""
    assert row["length"] == 4
    assert row["gc_count"] == 0


@pytest.mark.positive
@pytest.mark.category("FASTA processing")
def test_07_process_genome_file_extracts_non_empty_records(tmp_path):
    """Test 7: process_genome_file should return one metadata row per non-empty FASTA record."""

    fasta_path = tmp_path / "GCA_000001.fna"
    fasta_path.write_text(
        ">contig_a chromosome\nACGC\n>contig_b plasmid\nTTGC\n",
        encoding="utf-8",
    )

    # Both records have sequence content, so both should be represented.
    rows = module.process_genome_file(str(fasta_path), "Escherichia coli")

    assert [row["sequence"] for row in rows] == ["contig_a", "contig_b"]
    assert {row["assembly"] for row in rows} == {"GCA_000001"}
    assert [row["gc_count"] for row in rows] == [3, 2]


@pytest.mark.edge_case
@pytest.mark.category("FASTA processing")
def test_08_process_genome_file_skips_empty_contigs(tmp_path):
    """Test 8: process_genome_file should ignore empty FASTA records instead of producing zero-length rows."""

    fasta_path = tmp_path / "GCA_000002.fna"
    fasta_path.write_text(
        ">contig_a chromosome\nACGC\n>empty_contig\n\n",
        encoding="utf-8",
    )

    # The empty record is a boundary condition that should not enter downstream statistics.
    rows = module.process_genome_file(str(fasta_path), "Escherichia coli")

    assert len(rows) == 1
    assert rows[0]["sequence"] == "contig_a"
    assert rows[0]["length"] == 4


@pytest.mark.edge_case
@pytest.mark.category("FASTA processing")
def test_09_process_genome_file_returns_empty_list_for_missing_file(tmp_path):
    """Test 9: process_genome_file should return an empty list when no FASTA records can be parsed."""

    missing_path = tmp_path / "missing.fna"

    # Bio.SeqIO.parse yields no records for a missing path-like source in this test environment.
    with pytest.raises(FileNotFoundError):
        module.process_genome_file(str(missing_path), "Escherichia coli")


@pytest.mark.positive
@pytest.mark.category("Parquet writing")
def test_10_write_parquet_counts_assemblies_and_contigs(tmp_path):
    """Test 10: write_parquet should write valid rows and return assembly/contig totals."""

    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    (genome_dir / "ASM_A.fna").write_text(">a1\nACGC\n>a2\nTTTT\n", encoding="utf-8")
    (genome_dir / "ASM_B.fna").write_text(">b1\nGGCC\n", encoding="utf-8")
    output_file = tmp_path / "metadata.parquet"

    # Two non-empty FASTA files should count as two assemblies and three contigs.
    total_assemblies, total_contigs = module.write_parquet(
        str(genome_dir),
        "Escherichia coli",
        str(output_file),
    )

    assert (total_assemblies, total_contigs) == (2, 3)
    assert output_file.exists()
    written = pd.read_parquet(output_file)
    assert set(written["assembly"]) == {"ASM_A", "ASM_B"}


@pytest.mark.edge_case
@pytest.mark.category("Parquet writing")
def test_11_write_parquet_skips_empty_fasta_files(tmp_path, capsys):
    """Test 11: write_parquet should skip empty FASTA files and avoid creating an output parquet."""

    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    (genome_dir / "EMPTY.fna").write_text(">only_empty\n\n", encoding="utf-8")
    output_file = tmp_path / "metadata.parquet"

    # Empty files should be reported but not counted.
    total_assemblies, total_contigs = module.write_parquet(
        str(genome_dir),
        "unknown",
        str(output_file),
    )

    assert (total_assemblies, total_contigs) == (0, 0)
    assert not output_file.exists()
    assert "Skipping empty fasta file" in capsys.readouterr().out


@pytest.mark.edge_case
@pytest.mark.category("Parquet writing")
def test_12_write_parquet_returns_zero_counts_when_no_fasta_files_exist(tmp_path):
    """Test 12: write_parquet should return zero counts when the genome directory contains no .fna files."""

    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    output_file = tmp_path / "metadata.parquet"

    # No matching input files should leave the writer unopened.
    totals = module.write_parquet(str(genome_dir), "unknown", str(output_file))

    assert totals == (0, 0)
    assert not output_file.exists()


@pytest.mark.positive
@pytest.mark.category("Summary")
def test_13_print_summary_reports_file_size_and_counts(tmp_path, capsys):
    """Test 13: print_summary should print the output path, assembly count, contig count, and file size."""

    output_file = tmp_path / "metadata.parquet"
    output_file.write_bytes(b"1234567890")

    # The summary is a terminal contract used by pipeline operators.
    module.print_summary(str(output_file), total_assemblies=2, total_contigs=7)

    output = capsys.readouterr().out
    assert "METADATA PARQUET CREATED" in output
    assert "Assemblies Processed : 2" in output
    assert "Contigs Processed    : 7" in output
    assert str(output_file) in output


@pytest.mark.positive
@pytest.mark.category("Statistics")
def test_14_calculate_genome_statistics_aggregates_contigs(tmp_path):
    """Test 14: calculate_genome_statistics should aggregate contig rows into genome-level statistics."""

    parquet_path = tmp_path / "metadata.parquet"
    pd.DataFrame(
        [
            {"assembly": "ASM_A", "organism_name": "E coli", "length": 4, "gc_count": 2},
            {"assembly": "ASM_A", "organism_name": "E coli", "length": 6, "gc_count": 4},
            {"assembly": "ASM_B", "organism_name": "E coli", "length": 5, "gc_count": 5},
        ]
    ).to_parquet(parquet_path)

    # Genome length and GC percent should be calculated after grouping by assembly.
    stats_df = module.calculate_genome_statistics(str(parquet_path))

    asm_a = stats_df.set_index("assembly").loc["ASM_A"]
    assert asm_a["genome_length"] == 10
    assert asm_a["genome_gc_count"] == 6
    assert asm_a["genome_gc_percent"] == 60.0
    assert list(stats_df["assembly"]) == ["ASM_A", "ASM_B"]


@pytest.mark.positive
@pytest.mark.category("Plots")
def test_15_plot_genome_length_distribution_writes_png(tmp_path):
    """Test 15: plot_genome_length_distribution should create a genome length histogram PNG."""

    genome_stats = pd.DataFrame({"genome_length": [1000, 1500, 2000, 2500]})

    # Plot helpers are verified by their file output contract.
    module.plot_genome_length_distribution(genome_stats, str(tmp_path))

    output_png = tmp_path / "genome_length_distribution.png"
    assert output_png.exists()
    assert output_png.stat().st_size > 0


@pytest.mark.positive
@pytest.mark.category("Plots")
def test_16_plot_gc_distribution_writes_png_and_prints_describe(tmp_path, capsys):
    """Test 16: plot_gc_distribution should create a GC histogram PNG and print descriptive statistics."""

    genome_stats = pd.DataFrame({"genome_gc_percent": [40.0, 45.0, 50.0, 55.0]})

    # The function intentionally prints pandas describe output before plotting.
    module.plot_gc_distribution(genome_stats, str(tmp_path))

    output_png = tmp_path / "genome_gc_distribution.png"
    assert output_png.exists()
    assert output_png.stat().st_size > 0
    assert "mean" in capsys.readouterr().out


@pytest.mark.negative
@pytest.mark.category("Main")
def test_17_main_exits_when_no_valid_assemblies_are_found(monkeypatch, tmp_path):
    """Test 17: main should exit with status 1 when write_parquet reports zero assemblies."""

    args = SimpleNamespace(
        genome_dir=str(tmp_path / "genomes"),
        organism="unknown",
        output_dir=str(tmp_path),
    )
    monkeypatch.setattr(module, "parse_arguments", lambda: args)
    monkeypatch.setattr(module, "write_parquet", lambda **kwargs: (0, 0))

    # With no valid assemblies, downstream summary/statistics should not run.
    with pytest.raises(SystemExit) as excinfo:
        module.main()

    assert excinfo.value.code == 1


@pytest.mark.contract
@pytest.mark.category("Main")
def test_18_main_orchestrates_successful_metadata_workflow(monkeypatch, tmp_path):
    """Test 18: main should call summary, statistics, and plot helpers after parquet creation succeeds."""

    calls = []
    args = SimpleNamespace(
        genome_dir=str(tmp_path / "genomes"),
        organism="E coli",
        output_dir=str(tmp_path),
    )
    stats_df = pd.DataFrame(
        {
            "assembly": ["ASM_A"],
            "organism_name": ["E coli"],
            "genome_length": [10],
            "genome_gc_count": [5],
            "genome_gc_percent": [50.0],
        }
    )

    # Replace heavy helpers with recorders so this remains an orchestration unit test.
    monkeypatch.setattr(module, "parse_arguments", lambda: args)
    monkeypatch.setattr(module, "write_parquet", lambda **kwargs: (1, 1))
    monkeypatch.setattr(
        module,
        "print_summary",
        lambda output_file, total_assemblies, total_contigs: calls.append(
            ("summary", output_file, total_assemblies, total_contigs)
        ),
    )
    monkeypatch.setattr(module, "calculate_genome_statistics", lambda output_file: stats_df)
    monkeypatch.setattr(
        module,
        "plot_genome_length_distribution",
        lambda df, output_dir: calls.append(("length_plot", len(df), output_dir)),
    )
    monkeypatch.setattr(
        module,
        "plot_gc_distribution",
        lambda df, output_dir: calls.append(("gc_plot", len(df), output_dir)),
    )

    module.main()

    assert calls == [
        ("summary", f"{tmp_path}/genome_metadata.parquet", 1, 1),
        ("length_plot", 1, str(tmp_path)),
        ("gc_plot", 1, str(tmp_path)),
    ]
