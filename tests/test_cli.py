from predac_h5.cli import main


def test_model_info_cli(capsys):
    assert main(["model-info"]) == 0
    output = capsys.readouterr().out
    assert '"features_used": 128' in output


def test_vaccines_cli(capsys):
    assert main(["vaccines"]) == 0
    output = capsys.readouterr().out
    assert "A/Vietnam/1203/2004" in output
    assert len(output.strip().splitlines()) == 38
