#!/usr/bin/env python3
"""Remove wall-clock metadata from checker output before comparison."""
import json
import re
import sys


def strip_json(obj):
    if isinstance(obj, dict):
        return {k: strip_json(v) for k, v in obj.items() if k != "elapsed_seconds"}
    if isinstance(obj, list):
        return [strip_json(x) for x in obj]
    return obj


def main():
    mode, src = sys.argv[1], sys.argv[2]
    text = open(src, encoding="utf-8").read()
    if mode == "json":
        out = json.dumps(strip_json(json.loads(text)), indent=2) + "\n"
    elif mode == "time":
        lines = [re.sub(r"time [0-9.eE+-]+", "time X", line)
                 for line in text.splitlines()]
        out = "\n".join(lines) + ("\n" if text.endswith("\n") else "")
    else:
        raise SystemExit("mode must be json or time")
    sys.stdout.write(out)


if __name__ == "__main__":
    main()
