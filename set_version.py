import argparse
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def replace_version(content, pattern, version, path):
    updated, count = pattern.subn(
        lambda match: f'{match.group(1)}"{version}"', content, count=1
    )
    if count != 1:
        raise RuntimeError(f"Could not find the version in {path}")
    return updated


def main():
    parser = argparse.ArgumentParser(description="Set the project version")
    parser.add_argument("version", help="new project version")
    args = parser.parse_args()

    if not re.fullmatch(r"[0-9A-Za-z][0-9A-Za-z.+_-]*", args.version):
        parser.error("version contains unsupported characters")

    version_path = ROOT / "parabem" / "version.py"
    pixi_path = ROOT / "pixi.toml"

    with version_path.open("r", encoding="utf-8", newline="") as file:
        version_content = file.read()
    with pixi_path.open("r", encoding="utf-8", newline="") as file:
        pixi_content = file.read()

    version_content = replace_version(
        version_content,
        re.compile(r'(?m)^(__version__\s*=\s*)"[^"]*"'),
        args.version,
        version_path,
    )
    pixi_content = replace_version(
        pixi_content,
        re.compile(r'(?ms)^(\[workspace\]\s+.*?^version\s*=\s*)"[^"]*"'),
        args.version,
        pixi_path,
    )

    with version_path.open("w", encoding="utf-8", newline="") as file:
        file.write(version_content)
    with pixi_path.open("w", encoding="utf-8", newline="") as file:
        file.write(pixi_content)

    print(f"Set project version to {args.version}")


if __name__ == "__main__":
    main()
