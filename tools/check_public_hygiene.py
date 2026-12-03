#!/usr/bin/env python3
"""Audit tracked and non-ignored public files for workstation leaks and broken links."""
from __future__ import annotations

import argparse
import os
import posixpath
import re
import subprocess
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
SELF_REL = PurePosixPath("tools/check_public_hygiene.py")

FORBIDDEN_FILENAMES = {
    ".env",
    ".mcp.json",
    ".claude.json",
    "settings.local.json",
    ".DS_Store",
}
FORBIDDEN_TOP_DIRS = {"interview", "review", "slides", "data", "logs", "logs_kidney"}
FORBIDDEN_SUFFIXES = (".pyc", ".pptx", ".sqlite", ".sqlite3", ".db")

# Construct sensitive tokens via concatenation so even scanning this file directly stays clean.
_TOKENS = [
    "seedna" + r"\d*",
    r"n\.sun",
    "vm" + "17",
    "vm200" + r"(?:-dna)?",
    "sv" + "002",
    "pc" + "001",
    "gmo" + r"(?:[-_]\w+)?",
    "wslconfig",
    "humandb",
    "nipptdatabase",
    "canine",
    "see" + "DNA",
    "産学連携" + "技術試験",
    "想定" + "問答",
    "追加" + "問答",
    "人事" + "面接",
]

RULES = {
    "private-identifier": re.compile(
        r"(?<![A-Za-z0-9])(?:" + "|".join(_TOKENS) + r")(?![A-Za-z0-9])",
        re.IGNORECASE,
    ),
    "personal-path": re.compile(
        r"(?:(?<![\w/:])/(?:home|Users)/[\w.-]+"
        r"|(?<![A-Za-z0-9])[A-Za-z]:[/\\]+(?:Users|Documents and Settings)[/\\]+[\w.-]+"
        r"|(?<![\w/:])/mnt/[A-Za-z]/(?:Users|Documents and Settings)/[\w.-]+"
        r"|\bfile:///(?:[A-Za-z]:|home/|Users/|mnt/))",
        re.IGNORECASE,
    ),
    "absolute-project-checkout": re.compile(
        r"(?:/mnt/[a-z]/|[a-z]:[/\\])projects[/\\]",
        re.IGNORECASE,
    ),
    "private-network-host": re.compile(
        r"\b(?:[\w-]+\.)+(?:internal|lan|corp|local|localdomain|ts\.net)\b",
        re.IGNORECASE,
    ),
}

MD_INLINE_LINK = re.compile(r"\[[^\]]*\]\((<[^>]+>|[^\s)]+)(?:\s+[\"'][^\"']*[\"'])?\)")
HTML_ATTR_LINK = re.compile(r"""\b(?:src|href)\s*=\s*["']([^"']+)["']""", re.IGNORECASE)


def list_public_files(root: Path) -> list[str]:
    proc = subprocess.run(
        [
            "git",
            "-c",
            f"safe.directory={root.as_posix()}",
            "-C",
            str(root),
            "ls-files",
            "-z",
            "--cached",
            "--others",
            "--exclude-standard",
        ],
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"git ls-files failed in {root}")
    return sorted(
        {
            os.fsdecode(entry)
            for entry in proc.stdout.split(b"\0")
            if entry
        }
    )


def _resolve_rel_target(md_rel: str, raw_target: str) -> str | None:
    target = raw_target.strip()
    if target.startswith("<") and target.endswith(">"):
        target = target[1:-1].strip()
    if not target or target.startswith("#"):
        return None
    if any(ch in target for ch in ("<", ">", "{", "}", "$")):
        return None
    parsed = urlsplit(target)
    if parsed.scheme or parsed.netloc or not parsed.path or parsed.path.startswith("/"):
        return None
    joined = posixpath.normpath(posixpath.join(posixpath.dirname(md_rel), unquote(parsed.path)))
    return joined


def scan_repo(root: Path, *, check_links: bool = True) -> tuple[int, list[dict[str, object]]]:
    root = root.resolve()
    names = list_public_files(root)
    published = set(names)
    directories = {str(parent) for name in names for parent in PurePosixPath(name).parents}
    findings: list[dict[str, object]] = []
    scanned = 0

    def report(path_str: str, line: int, code: str) -> None:
        findings.append({"path": path_str, "line": line, "code": code})

    for name in names:
        rel = PurePosixPath(name)
        if rel == SELF_REL:
            continue
        if rel.is_absolute() or ".." in rel.parts:
            report(name, 0, "unsafe-path")
            continue
        if rel.parts[0] in FORBIDDEN_TOP_DIRS:
            report(name, 0, "forbidden-directory")
            continue
        if any(
            part in FORBIDDEN_FILENAMES
            or part.startswith(".env.")
            or part in {"__pycache__", "__MACOSX"}
            or part.startswith("._")
            for part in rel.parts
        ):
            report(name, 0, "forbidden-file")
            continue
        if name.lower().endswith(FORBIDDEN_SUFFIXES):
            report(name, 0, "forbidden-binary")
            continue

        file_path = root.joinpath(*rel.parts)
        if file_path.is_symlink():
            report(name, 0, "symlink")
            continue
        if not file_path.is_file():
            report(name, 0, "missing-file")
            continue

        scanned += 1
        for label, pattern in RULES.items():
            if pattern.search(rel.as_posix()):
                report(name, 0, f"filename-{label}")

        raw = file_path.read_bytes()
        if b"\0" in raw:
            continue
        text = raw.decode("utf-8-sig", errors="replace")
        fence: str | None = None

        for line_no, line in enumerate(text.splitlines(), 1):
            for label, pattern in RULES.items():
                if pattern.search(line):
                    report(name, line_no, label)

            if not check_links or not name.lower().endswith(".md"):
                continue

            marker = re.match(r"^\s*(`{3,}|~{3,})", line)
            if marker:
                tok = marker.group(1)
                if fence is None:
                    fence = tok
                elif tok[0] == fence[0] and len(tok) >= len(fence):
                    fence = None
                continue
            if fence is not None:
                continue

            stripped = re.sub(r"`+[^`]*`+", "", line)
            targets = MD_INLINE_LINK.findall(stripped) + HTML_ATTR_LINK.findall(stripped)
            for target in targets:
                resolved = _resolve_rel_target(name, target)
                if resolved is not None and resolved not in published and resolved not in directories:
                    report(name, line_no, f"broken-link:{resolved}")

    return scanned, findings


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=ROOT)
    parser.add_argument("--skip-markdown-links", action="store_true")
    args = parser.parse_args(argv)

    scanned, findings = scan_repo(args.root, check_links=not args.skip_markdown_links)
    for item in findings:
        print(f"{item['path']}:{item['line']}: {item['code']}")
    if findings:
        print(f"Public hygiene failed ({len(findings)} findings across {scanned} files).")
        return 1
    print(f"Public hygiene passed ({scanned} files checked, 0 findings).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
