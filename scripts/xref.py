#!/usr/bin/env python3
"""論文間の相互参照番号 papers/common/xref-data.tex を作る。

使い方（全論文を組版した後）:
    python3 scripts/xref.py [auxのあるディレクトリ]     # 既定は build/
    python3 scripts/xref.py --check [ディレクトリ]      # 書き換えず、ずれがあれば失敗
番号が変わった論文があれば、もう一度全体を組版する。
"""
import os
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PAPERS = ROOT / "papers"


def main(argv):
    check = "--check" in argv
    argv = [a for a in argv if a != "--check"]
    aux = pathlib.Path(argv[0]) if argv else ROOT / "build"
    used = set()
    for f in list(PAPERS.glob("*.tex")) + list((PAPERS / "sections").glob("*.tex")):
        used |= set(re.findall(r"\\xr\{([^}]+)\}\{([^}]+)\}", f.read_text()))
    lines, bad = [], []
    # 外部論文の引用は固定版。通常は確認済みの11個の番号を使う。
    # SUSPENSION_AUX を与えれば、外部の組版結果から読み直せる。
    external = "relative-wrapped-suspension"
    out = PAPERS / "common" / "xref-data.tex"
    old = out.read_text() if out.exists() else ""
    labels = {}
    for paper in sorted({p for p, _ in used}):
        path = aux / f"{paper}.aux"
        if paper == external:
            if not os.getenv("SUSPENSION_AUX"):
                pattern = r"\\@namedef\{xr@" + re.escape(external) + r"@([^}]+)\}\{([^}]+)\}"
                labels[paper] = dict(re.findall(pattern, old))
                continue
            path = pathlib.Path(os.environ["SUSPENSION_AUX"])
        if not path.exists():
            bad.append(f"{path} がない")
            continue
        labels[paper] = dict(re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]*)\}", path.read_text()))
    for paper, lab in sorted(used):
        if paper in labels:
            if lab in labels[paper]:
                lines.append(rf"\@namedef{{xr@{paper}@{lab}}}{{{labels[paper][lab]}}}")
            else:
                bad.append(f"{paper}: ラベル {lab} がない")
    if bad:
        sys.exit("\n".join(bad))
    text = ("% scripts/xref.py が生成。手で編集しない。\n\\makeatletter\n"
            + "\n".join(lines) + "\n\\makeatother\n")
    if check:
        if old != text:
            sys.exit("xref-data.tex が最新でない")
    elif old != text:
        out.write_text(text)
        print("updated", out.relative_to(ROOT), len(lines))
        return
    print("xref-data.tex OK", len(lines))


if __name__ == "__main__":
    main(sys.argv[1:])
