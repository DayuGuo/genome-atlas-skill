#!/usr/bin/env python3
"""Static checks for the pipeline.

Shell scripts are parsed with bash -n. Every Python file is compiled, then
executed in a subprocess. A NameError fails the run: that is how an f-string
docstring which mentions NAME_EN before config is imported gets caught.
Pipeline scripts are expected to stop on a missing package or missing input;
those errors are not failures. The small library modules must import cleanly.

Also checks that the root skill still has its frontmatter and does not pin
the pre-fix snapshot.
"""
from __future__ import annotations

import ast
import builtins
import subprocess
import sys
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PY_DIRS = (ROOT / "array", ROOT / "wgs")
LIBRARIES = {
    ROOT / "array" / "scripts" / "config.py",
    ROOT / "array" / "panel" / "report_i18n.py",
    ROOT / "wgs" / "scripts" / "wgsconfig.py",
}
RUNNER = textwrap.dedent(
    """\
    import pathlib, sys, traceback
    path, library = sys.argv[1], sys.argv[2] == "1"
    src = pathlib.Path(path).read_text(encoding="utf-8")
    try:
        code = compile(src, path, "exec")
    except SyntaxError:
        traceback.print_exc()
        sys.exit(2)
    ns = {"__name__": "__main__", "__file__": path}
    try:
        exec(code, ns)
    except NameError:
        traceback.print_exc()
        sys.exit(3)
    except SystemExit as exc:
        if library and exc.code not in (0, None):
            print(f"library exited {exc.code}", file=sys.stderr)
            sys.exit(4)
        sys.exit(0)
    except Exception:
        if library:
            traceback.print_exc()
            sys.exit(4)
        sys.exit(0)
    """
)


def python_files():
    files = []
    for base in PY_DIRS:
        files.extend(p for p in base.rglob("*.py") if p.is_file())
    return sorted(files)


def shell_files():
    files = []
    for base in PY_DIRS:
        files.extend(p for p in base.rglob("*.sh") if p.is_file())
    return sorted(files)


def check_shell():
    errors = []
    for path in shell_files():
        proc = subprocess.run(["bash", "-n", str(path)], capture_output=True, text=True)
        if proc.returncode != 0:
            errors.append(f"{path.relative_to(ROOT)}: {proc.stderr.strip()}")
    return errors


def unbound_fstrings(path: Path):
    """Module-level f-strings whose formatted value is a name not yet bound.

    This is the 09b / 20 bug: the docstring is an f-string, so {NAME_EN} runs
    before `from wgsconfig import *`.
    """
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    bound = set(dir(builtins))
    star = False
    found = []

    def note(node, lineno):
        if star or node is None:
            return
        for sub in ast.walk(node):
            if not isinstance(sub, ast.JoinedStr):
                continue
            for part in sub.values:
                if isinstance(part, ast.FormattedValue) and isinstance(part.value, ast.Name):
                    if part.value.id not in bound:
                        found.append(f"{path.relative_to(ROOT)}:{lineno}: f-string uses {part.value.id} before it is defined")

    def bind(target):
        if isinstance(target, ast.Name):
            bound.add(target.id)
        elif isinstance(target, (ast.Tuple, ast.List)):
            for elt in target.elts:
                bind(elt)
        elif isinstance(target, ast.Starred):
            bind(target.value)

    for stmt in tree.body:
        if isinstance(stmt, ast.Import):
            for alias in stmt.names:
                bound.add(alias.asname or alias.name.split(".")[0])
        elif isinstance(stmt, ast.ImportFrom):
            if any(alias.name == "*" for alias in stmt.names):
                star = True
            else:
                for alias in stmt.names:
                    bound.add(alias.asname or alias.name)
        elif isinstance(stmt, ast.Assign):
            note(stmt.value, stmt.lineno)
            for target in stmt.targets:
                bind(target)
        elif isinstance(stmt, ast.AnnAssign):
            note(stmt.value, stmt.lineno)
            bind(stmt.target)
        elif isinstance(stmt, ast.Expr):
            note(stmt.value, stmt.lineno)
        elif isinstance(stmt, (ast.FunctionDef, ast.AsyncFunctionDef)):
            for deco in stmt.decorator_list:
                note(deco, getattr(deco, "lineno", stmt.lineno))
            for default in list(stmt.args.defaults) + list(stmt.args.kw_defaults):
                note(default, stmt.lineno)
            bound.add(stmt.name)
        elif isinstance(stmt, ast.ClassDef):
            bound.add(stmt.name)
        elif isinstance(stmt, ast.If):
            note(stmt.test, stmt.lineno)
    return found


def check_import(path: Path):
    library = path in LIBRARIES
    proc = subprocess.run(
        [sys.executable, "-c", RUNNER, str(path), "1" if library else "0"],
        capture_output=True,
        text=True,
        timeout=60,
        cwd=ROOT,
    )
    if proc.returncode == 0:
        return None
    tail = (proc.stderr or proc.stdout).strip().splitlines()
    detail = "\n".join(tail[-12:])
    return f"{path.relative_to(ROOT)} failed import check (exit {proc.returncode}):\n{detail}"


def bash_fences(text: str):
    fences = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("```bash"):
            i += 1
            body = []
            while i < len(lines) and not lines[i].startswith("```"):
                body.append(lines[i])
                i += 1
            fences.append("\n".join(body) + "\n")
        i += 1
    return fences


def check_skill():
    path = ROOT / "SKILL.md"
    text = path.read_text(encoding="utf-8")
    errors = []
    if not text.startswith("---\n"):
        errors.append("SKILL.md is missing YAML frontmatter")
        return errors
    end = text.find("\n---", 4)
    if end < 0:
        errors.append("SKILL.md frontmatter is not closed")
        return errors
    front = text[4:end]
    if "name: genome-atlas\n" not in front and "name: genome-atlas\r\n" not in front:
        errors.append("SKILL.md frontmatter name must be genome-atlas")
    if "description:" not in front:
        errors.append("SKILL.md frontmatter is missing description")
    if "3a8f5f4" in text:
        errors.append("SKILL.md still pins the pre-fix commit")
    if "v1.0.0" not in text:
        errors.append("SKILL.md does not mention the v1.0.0 release pin")
    for n, body in enumerate(bash_fences(text), 1):
        proc = subprocess.run(["bash", "-n"], input=body, capture_output=True, text=True)
        if proc.returncode != 0:
            errors.append(f"SKILL.md bash fence {n}: {proc.stderr.strip()}")
    return errors


def main():
    errors = []
    errors.extend(check_shell())
    errors.extend(check_skill())
    for path in python_files():
        try:
            errors.extend(unbound_fstrings(path))
        except SyntaxError as exc:
            errors.append(f"{path.relative_to(ROOT)}: {exc}")
    for path in python_files():
        try:
            msg = check_import(path)
        except subprocess.TimeoutExpired:
            msg = f"{path.relative_to(ROOT)}: import check timed out"
        if msg:
            errors.append(msg)
    if errors:
        print("\n".join(errors), file=sys.stderr)
        print(f"\n{len(errors)} check(s) failed", file=sys.stderr)
        return 1
    n_py = len(list(python_files()))
    n_sh = len(list(shell_files()))
    print(f"ok: {n_sh} shell scripts, {n_py} python files, skill frontmatter")
    return 0


if __name__ == "__main__":
    sys.exit(main())
