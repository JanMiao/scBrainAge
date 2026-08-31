from scbrainage import __version__
from scbrainage.cli import build_parser


def test_version() -> None:
    assert __version__ == "0.3.0"


def test_cli_has_six_subcommands() -> None:
    parser = build_parser()
    choices = next(
        action.choices for action in parser._actions if action.dest == "command"
    )
    assert set(choices) == {
        "train",
        "annotate",
        "pseudobulk",
        "correct-batch",
        "predict",
        "run",
    }
