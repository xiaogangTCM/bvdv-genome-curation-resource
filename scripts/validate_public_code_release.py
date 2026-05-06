from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEXT_EXTS = {".py", ".md", ".txt", ".yml", ".yaml", ".json", ".cff", ".toml", ".ini", ".ps1", ".sh", ".tsv"}
FORBIDDEN = ["E:" + "\\", "E:" + "/", "\u5e72" + "\u79d1\u7814", "\u6570\u636e" + "\u5e93", "BVDV" + "\u5e93", "Co" + "dex", "Chat" + "GPT", "heart" + "beat"]
PLACEHOLDER_RE = re.compile(r"\[[A-Z0-9]+(?:_[A-Z0-9]+)+\]")

def main() -> int:
    issues = []
    for path in sorted(ROOT.rglob("*")):
        if ".git" in path.parts or not path.is_file() or path.suffix.lower() not in TEXT_EXTS:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        rel = path.relative_to(ROOT).as_posix()
        for marker in FORBIDDEN:
            if marker in text:
                issues.append((rel, "forbidden_local_path_text", marker))
        for placeholder in sorted(set(PLACEHOLDER_RE.findall(text))):
            issues.append((rel, "unresolved_placeholder", placeholder))
        if "\ufffd" in text:
            issues.append((rel, "encoding_replacement_character", "U+FFFD"))
    if issues:
        for rel, kind, detail in issues:
            print(f"FAIL\t{rel}\t{kind}\t{detail}")
        return 1
    print("PASS\tpublic code release text scan")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
