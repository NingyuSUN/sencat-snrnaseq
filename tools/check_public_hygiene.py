#!/usr/bin/env python3
"""Audit tracked and non-ignored public files for workstation leaks and broken links."""
from __future__ import annotations

import argparse
import hashlib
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
FORBIDDEN_TOP_DIRS = {"review", "slides", "data", "logs", "logs_kidney"}
FORBIDDEN_SUFFIXES = (".pyc", ".pptx", ".sqlite", ".sqlite3", ".db")


class DigestRule:
    """Match private identifiers by salted SHA-256 digest, so this public file does not spell them out.

    ``exact`` identifiers match as whole tokens (letters and digits, optionally joined by dots or
    hyphens; case-insensitive). ``numbered`` identifiers may also be followed by digits.
    ``phrases`` maps a length to digests of CJK phrases of that length.
    Print the digest of a new identifier with ``python tools/check_public_hygiene.py --digest VALUE``.
    """

    _word = re.compile(r"[A-Za-z0-9]+(?:[.\-][A-Za-z0-9]+)*")
    _cjk = re.compile(r"[\u3040-\u30ff\u3400-\u9fff]+")
    _max_parts = 4

    def __init__(self, salt, exact, numbered=(), phrases=None):
        self.salt = salt.encode("utf-8")
        self.exact = frozenset(exact)
        self.numbered = frozenset(numbered)
        self.phrases = {size: frozenset(items) for size, items in (phrases or {}).items()}

    def digest(self, value):
        return hashlib.sha256(self.salt + value.casefold().encode("utf-8")).hexdigest()

    def _word_hit(self, word):
        parts = re.split(r"([.\-])", word)
        count = (len(parts) + 1) // 2
        for start in range(count):
            if not parts[2 * start][:1].isalpha():
                continue
            for stop in range(start, min(count, start + self._max_parts)):
                candidate = "".join(parts[2 * start : 2 * stop + 1])
                if self.digest(candidate) in self.exact:
                    return True
                stem = candidate.rstrip("0123456789")
                if stem and self.digest(stem) in self.numbered:
                    return True
        return False

    def search(self, text):
        if any(self._word_hit(word) for word in set(self._word.findall(text))):
            return True
        for run in set(self._cjk.findall(text)):
            for size, digests in self.phrases.items():
                for offset in range(len(run) - size + 1):
                    if self.digest(run[offset : offset + size]) in digests:
                        return True
        return False


PRIVATE_IDENTIFIERS = DigestRule(
    "sencat-snrnaseq/public-hygiene/v2/",
    exact={
        "29893498cfffc9e35b08a27dec894584479193f016bbfe4e192e45744ed4284e",
        "2c9efbd5c6e1ddc7c06dca7fc9da337ad9c6232c151d67c172538c492cde61c6",
        "561351c1ed0b6197a738285035ff4577c56e3ae2aeafc246995f9ce8fff64c67",
        "6b86897aa8a6a44a772e96d0fcf4947f3f83b84a83369a52c33dd319bcdaede5",
        "a4ef081e6e828bc03d89bf3b09c577bff085fb9a511c59b8042591993f14304b",
        "d1a2863628eeaf57812bc05a004abb45427b98a19069267505b820f691c6a420",
        "d5f9d7f2c801b3f1d1dafdc8f1e75b278f909f3b308ce478d4ebce2876f52201",
        "d94c835c14d0eacadb502986fc729419b1e503537b3186687fbb1ed733170ea9",
        "f1de7091166dde66e064a21244c59fd5fcd5793f164eb97ff8c6d3a2b5551e35",
        "f2e64a08dfe46a3832cddbf8ce1fc4a07ffa265035f0fec7a77cb73c4ef7c3ab",
    },
    numbered={
        "157a6ec8c21967674eb37207f6311dd5d4f30627facd112b6fffe718769ddc69",
    },
    phrases={
        4: {
            "7f33cd8b4188beb7893d9b86743add090bdbcb235406d0dd5a1a2cfc03f55858",
            "a292b48e9364a5b6219a079bf668d3e7a844c067def962cf09cd2a4b1ed156a8",
            "fbbdb69281c7fe3ad0bec652fec4b1e4c0ce17ccbe3389c562310bac7393c556",
        },
        8: {
            "318a8d5803b0bf81b8183d70f607e50e01c633b339a7ad53391687e112e0fd18",
        },
    },
)
FORBIDDEN_TOP_DIR_DIGESTS = frozenset(
    {
        "0adaf43ed54304d2f842b4ae94c59011496cf4d6b72b9c0751bbed2dbda148eb",
    }
)

RULES = {
    "private-identifier": PRIVATE_IDENTIFIERS,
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
        if (
            rel.parts[0] in FORBIDDEN_TOP_DIRS
            or PRIVATE_IDENTIFIERS.digest(rel.parts[0]) in FORBIDDEN_TOP_DIR_DIGESTS
        ):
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
        # The digest rule is screened once per file; lines are searched only when the file has a hit.
        active = {
            label: pattern
            for label, pattern in RULES.items()
            if not isinstance(pattern, DigestRule) or pattern.search(text)
        }

        for line_no, line in enumerate(text.splitlines(), 1):
            for label, pattern in active.items():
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
    parser.add_argument("--digest", metavar="VALUE", help="print the digest of a private identifier and exit")
    args = parser.parse_args(argv)
    if args.digest:
        print(PRIVATE_IDENTIFIERS.digest(args.digest))
        return 0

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
