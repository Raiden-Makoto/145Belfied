"""Hide local user paths in text emitted by third-party tools."""

import re
import sys
from pathlib import Path

PROJECT_ROOT = str(Path(__file__).resolve().parents[2])
HOME = str(Path.home())


def redact_paths(text):
    text = text.replace(PROJECT_ROOT + "/", "")
    text = text.replace(PROJECT_ROOT, "[PROJECT]")
    if HOME != "/":
        text = text.replace(HOME, "[USER_HOME]")
    text = re.sub(r"/(?:Users|home)/[^/\s\"']+", "[USER_HOME]", text)
    text = re.sub(r"(?:/private)?/var/folders/[^\s\"']+", "[TEMP]", text)
    text = re.sub(r"\bby\s+" + re.escape(Path.home().name) + r"\b", "by [USER]", text)
    return text


if __name__ == "__main__":
    for line in sys.stdin:
        sys.stdout.write(redact_paths(line))
        sys.stdout.flush()
