import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
from path_privacy import HOME, PROJECT_ROOT, redact_paths


def test_project_and_external_paths_hide_user_directories():
    assert redact_paths(PROJECT_ROOT + "/tools/3S3P/3S3P.pdb") == "tools/3S3P/3S3P.pdb"
    assert redact_paths(HOME + "/private/file.txt") == "[USER_HOME]/private/file.txt"
    assert redact_paths("/home/example/data.csv") == "[USER_HOME]/data.csv"
    assert redact_paths("/private/var/folders/aa/bb/T/file.csv") == "[TEMP]"


def test_formatted_log_and_exception_can_be_redacted_without_altering_message():
    record = logging.LogRecord("test", logging.INFO, "", 1,
        "Reading %s", (PROJECT_ROOT + "/runs/sampling.toml",), None)
    assert redact_paths(logging.Formatter().format(record)) == "Reading runs/sampling.toml"


def test_tool_banner_hides_local_username():
    assert redact_paths("Started by " + Path.home().name) == "Started by [USER]"
