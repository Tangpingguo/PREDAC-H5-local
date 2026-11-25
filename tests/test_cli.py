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


def test_references_cli_lists_h5nx_metadata(capsys):
    assert main(["references", "--details", "--subtype", "H5N8"]) == 0
    lines = capsys.readouterr().out.strip().splitlines()
    assert lines[0] == (
        "virus\tsubtype\tclade\tis_vaccine\tsource\tlegacy_name"
    )
    assert len(lines) == 9
    assert all(line.split("\t")[1] == "H5N8" for line in lines[1:])


def test_references_cli_has_full_catalogue(capsys):
    assert main(["references"]) == 0
    assert len(capsys.readouterr().out.strip().splitlines()) == 190
