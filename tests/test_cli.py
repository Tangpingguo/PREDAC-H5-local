from pathlib import Path

import predac_h5.cli as cli
from predac_h5.cli import main


def test_model_info_cli(capsys):
    assert main(["model-info"]) == 0
    output = capsys.readouterr().out
    assert '"features_used": 128' in output


def test_vaccines_cli(capsys):
    assert main(["vaccines"]) == 0
    output = capsys.readouterr().out
    assert "A/Viet_Nam/1203/2004" in output
    assert "A/chicken/Ghana/20/2015" in output
    assert len(output.strip().splitlines()) == 42


def test_vaccines_cli_filters_metadata(capsys):
    assert main(["vaccines", "--details", "--subtype", "H5N8"]) == 0
    lines = capsys.readouterr().out.strip().splitlines()
    assert lines[0] == (
        "virus\tsubtype\tclade\tis_vaccine\tsource\tlegacy_name"
    )
    assert len(lines) == 3
    assert all(line.split("\t")[1] == "H5N8" for line in lines[1:])
    assert all(line.split("\t")[3] == "1" for line in lines[1:])


def test_run_short_options_reach_pipeline(monkeypatch, capsys):
    calls = []

    def fake_run(input_path, output_dir, **kwargs):
        calls.append((input_path, output_dir, kwargs))
        return Path(output_dir)

    monkeypatch.setattr(cli, "run_batch", fake_run)
    assert main([
        "run", "-i", "queries.fasta", "-o", "results",
        "-v", "all", "-s",
    ]) == 0
    input_path, output_dir, options = calls[0]
    assert (input_path, output_dir) == ("queries.fasta", "results")
    assert options["vaccines"] == "all"
    assert options["skip_tree"] is True
    assert "results/report.html" in capsys.readouterr().out


def test_run_defaults_to_results_directory():
    args = cli.build_parser().parse_args(["run", "-i", "queries.fasta"])
    assert args.output_dir == "results"
    assert not hasattr(args, "name")
