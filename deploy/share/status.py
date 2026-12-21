"""Read the live private/shared pointers and report whether the shared base is current."""
import json
import subprocess
from pathlib import Path


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args], text=True).strip()


def status(base=Path("/Volumes/T7/BorrowingStudio")):
    manifest = json.loads((base / "share/deployment.json").read_text())
    private = (base / "current").resolve(strict=True)
    shared = (base / "shared-current").resolve(strict=True)
    private_commit = git(private, "rev-parse", "HEAD")
    shared_commit = git(shared, "rev-parse", "HEAD")
    private_changes = git(private, "status", "--porcelain").splitlines()
    shared_changes = git(shared, "status", "--porcelain").splitlines()
    source_commit = manifest["private_base_commit"]
    return {
        "private_release": str(private), "private_commit": private_commit,
        "shared_release": str(shared), "shared_commit": shared_commit,
        "shared_private_base": source_commit,
        "private_uncommitted_files": private_changes,
        "shared_uncommitted_files": shared_changes,
        "shared_base_is_current": private_commit == source_commit and not private_changes and not shared_changes,
        "shared_matches_record": shared_commit == manifest["shared_commit"] and not shared_changes,
        "deployed_at": manifest["deployed_at"],
        "private_changes_since_shared_base": git(private, "log", "--oneline", f"{source_commit}..HEAD").splitlines(),
        "policy": "Independent releases; compare, test and deploy shared updates explicitly.",
    }


if __name__ == "__main__":
    print(json.dumps(status(), ensure_ascii=False, indent=2))
