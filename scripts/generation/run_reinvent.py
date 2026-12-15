"""Launch REINVENT with local user paths redacted from logs and console text."""

import logging
import sys
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from path_privacy import redact_paths


class PrivateStream:
    def __init__(self, stream):
        self.stream = stream

    def write(self, text):
        self.stream.write(redact_paths(text))
        return len(text)

    def __getattr__(self, name):
        return getattr(self.stream, name)


original_format = logging.Formatter.format


def private_format(self, record):
    return redact_paths(original_format(self, record))


logging.Formatter.format = private_format
sys.stdout = PrivateStream(sys.stdout)
sys.stderr = PrivateStream(sys.stderr)
sys.excepthook = lambda *error: sys.stderr.write("".join(traceback.format_exception(*error)))

from reinvent.Reinvent import main_script

if __name__ == "__main__":
    main_script()
