"""Which checks do the changed files need, and why?

    python3 .github/scripts/choose_checks.py            against main on GitHub (preview)
    python3 .github/scripts/choose_checks.py <commit>   against another commit

GitHub runs this same file. The list of checks is in mise.toml, and mise matches the files.
This script adds what mise cannot do: it leaves out R files in which only comments changed,
and it stops with an error when a changed file is on no list. Only committed changes count,
as on GitHub.

    --needs-r   only print whether R is needed to choose (true or false)

Needs git, mise and, when an R file changed, R. Only Python's own packages.
"""

import json
import os
import re
import subprocess
import sys

# The kinds of change (from changed_code.R) that do not count for a check with
# this tag
IGNORED = {"not-comments": {"comments"}, "only-code": {"comments", "docs"}}
# The jobs in ci.yaml that only choose, or keep a list
NO_CHECKS = {"changes", "r-code", "same-choice", "versions"}


def run(*command):
    try:
        done = subprocess.run(command, capture_output=True, text=True, check=False)
    except FileNotFoundError:
        sys.exit(f"{command[0]} is not installed, or not on the PATH")
    if done.returncode != 0:
        sys.exit(f"This failed: {' '.join(command)}\n{done.stderr}")
    return done.stdout


def commit_exists(commit):
    command = ["git", "cat-file", "-e", commit + "^{commit}"]
    return subprocess.run(command, capture_output=True, check=False).returncode == 0


def ignored_kinds(check):
    return set().union(*(IGNORED.get(tag, set()) for tag in check["tags"]))


def list_checks():
    """The tasks with the tag `check`, and the names of those with the tag `always`. Each must
    be a job that ci-ok waits for in ci.yaml, and each of those jobs a task."""
    tasks = json.loads(run("mise", "tasks", "ls", "--json"))
    checks = {task["name"]: task for task in tasks if "check" in task["tags"]}
    always = [task["name"] for task in tasks if "always" in task["tags"]]
    with open(".github/workflows/ci.yaml", encoding="utf-8") as file:
        needs = re.search(r"^  ci-ok:\n    needs: \[(.*)\]", file.read(), re.MULTILINE)
    jobs = set(needs[1].split(", ")) - NO_CHECKS if needs else set()
    if jobs != {*checks, *always}:
        differ = ", ".join(sorted(jobs ^ {*checks, *always}))
        sys.exit(
            f"Not in both mise.toml and ci.yaml: {differ}\n"
            "Every check is a task in mise.toml and a job that ci-ok needs in ci.yaml."
        )
    return checks, always


def files_per_check(base, checks):
    """The changed files that mise found for every check, and those that need none.
    `mise.toml` counts for all."""
    options = ["--affected", "--affected-committed", "--affected-json"]
    affected = json.loads(run("mise", "run", *options, "--affected-base", base, "*"))
    files = {name: [] for name in [*checks, "no-check"]}
    for task in affected["tasks"]:
        if task["name"] in files:
            reasons = [reason.get("path", "always") for reason in task["reasons"]]
            files[task["name"]] = sorted(set(reasons))
    return files


def is_r(file):
    """Can only a part of this file matter? In a package other R files, such as the CI
    scripts, always count. Elsewhere, as in a simulation study, it holds for every R file."""
    if not os.path.exists("DESCRIPTION"):
        return file.endswith(".R")
    return file == "DESCRIPTION" or (file.startswith(("R/", "tests/")) and file.endswith(".R"))


def r_files(files, checks):
    """The files where it matters what changed in them. For the slow tests also NAMESPACE."""
    found = set()
    for name, check in checks.items():
        if ignored_kinds(check):
            found.update(file for file in files[name] if is_r(file))
        if "only-used" in check["tags"] and "NAMESPACE" in files[name]:
            found.add("NAMESPACE")
    return sorted(found)


def kinds_of_change(base, files):
    files = [file for file in files if is_r(file)]
    if not files:
        return {}
    lines = run("Rscript", ".github/scripts/changed_code.R", base, *files).splitlines()
    return {path: kind for kind, path in (line.split("\t", 1) for line in lines)}


def not_used(base, checks, files, kinds):
    """The files with changed code that no slow test uses. Only for a check with the tag
    `only-used`."""
    looked_at = [
        file
        for name, check in checks.items()
        if "only-used" in check["tags"]
        for file in files[name]
        if file == "NAMESPACE" or (is_r(file) and kinds.get(file) not in ignored_kinds(check))
    ]
    if not looked_at:
        return set()
    used = run("Rscript", ".github/scripts/slow_tests.R", "affected", base).splitlines()
    return set(looked_at) - set(used)


def shorten(files):
    more = len(files) - 3
    return ", ".join(files[:3]) + (f" and {more} more" if more > 0 else "")


def report(checks, always, files, counted, unknown, unused):
    width = max(len(name) for name in [*checks, *always])
    lines = [f"{name:<{width}}  runs  every time" for name in always]
    for name in checks:
        if counted[name]:
            why = shorten(counted[name])
        elif files[name] and "only-used" in checks[name]["tags"] and unused & set(files[name]):
            why = "no slow test uses the code changed in " + shorten(files[name])
        elif files[name]:
            why = "only comments or details changed in " + shorten(files[name])
        else:
            why = "none of its files changed"
        lines.append(f"{name:<{width}}  {'runs' if counted[name] else '-':<4}  {why}")
    if unknown:
        lines += ["", "On no list in mise.toml:"] + [f"  {file}" for file in unknown]
    return "\n".join(lines)


def main():
    arguments = [argument for argument in sys.argv[1:] if argument != "--needs-r"]
    on_github = "GITHUB_OUTPUT" in os.environ
    os.chdir(run("git", "rev-parse", "--show-toplevel").strip())
    checks, always = list_checks()

    if not arguments and not on_github:
        run("git", "fetch", "--quiet", "origin")
    base = arguments[0] if arguments else "origin/main"
    if not commit_exists(base):
        # after a forced push GitHub can name a commit that is gone
        print("false" if "--needs-r" in sys.argv else f"No commit {base}: every check runs")
        write_github(list(checks), "Every check runs", "--needs-r" in sys.argv)
        return
    base = run("git", "merge-base", base, "HEAD").strip()

    files = files_per_check(base, checks)
    look_into = r_files(files, checks)
    if "--needs-r" in sys.argv:
        print("true" if look_into else "false")
        return

    kinds = kinds_of_change(base, look_into)
    unused = not_used(base, checks, files, kinds)
    counted = {
        name: [
            file
            for file in files[name]
            if kinds.get(file) not in ignored_kinds(check)
            and not ("only-used" in check["tags"] and file in unused)
        ]
        for name, check in checks.items()
    }
    # not the deleted files: their line in mise.toml may be gone too
    options = ["--name-only", "--no-renames", "--diff-filter=d", "-z"]
    changed = set(filter(None, run("git", "diff", *options, base, "HEAD").split("\0")))
    unknown = sorted(changed - set().union(*files.values()))
    text = report(checks, always, files, counted, unknown, unused)
    print(text)
    if not on_github and run("git", "status", "--porcelain"):
        print("\nNot counted: changes that are not committed yet.")
    write_github([name for name in checks if counted[name]], text)
    if unknown:
        start = "::error::" if on_github else "ERROR: "
        sys.exit(
            f"\n{start}No check knows {shorten(unknown)}. Add it in mise.toml to the checks that "
            "use it, or to no-check when it needs none."
        )


def write_github(chosen, text, skip=False):
    if skip or "GITHUB_OUTPUT" not in os.environ:
        return
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as file:
        file.write(f"checks={json.dumps(chosen)}\n")
    with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as file:
        file.write(f"```\n{text}\n```\n")


if __name__ == "__main__":
    main()
