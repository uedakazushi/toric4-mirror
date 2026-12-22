#!/bin/sh
# 全論文の組版、論文間の参照、全検算。push の前に実行する。
#   sh scripts/check_all.sh          すべて
#   sh scripts/check_all.sh papers   組版と参照だけ
set -u
cd "$(dirname "$0")/.." || exit 1
mkdir -p build
status=0
typeset_all() {
  for f in papers/*.tex; do
    p=$(basename "$f" .tex)
    (cd papers && for i in 1 2 3; do
       lualatex -synctex=1 -interaction=nonstopmode -halt-on-error -file-line-error \
         -output-directory=../build "$p.tex" >"../build/$p.console" 2>&1 || exit 1
     done) || { echo "NG   $p"; grep -E '^(!|[^ ]+\.tex:[0-9]+:)' "build/$p.console" | head -5; status=1; }
  done
}
typeset_all
before=$(cat papers/common/xref-data.tex 2>/dev/null)
python3 scripts/xref.py build || exit 1
[ "$before" = "$(cat papers/common/xref-data.tex)" ] || typeset_all
python3 scripts/xref.py --check build || status=1
for f in papers/*.tex; do
  p=$(basename "$f" .tex)
  n=$(grep -acE 'undefined|multiply defined' "build/$p.log")
  [ "$n" = 0 ] || { echo "NG   $p: 未定義または重複した参照 $n"; status=1; }
  echo "$p: $(grep -aoE '[0-9]+ pages' "build/$p.log")"
done
# 命令の \ の抜け（quad など）は組版エラーにならないので別に調べる
if grep -rnE '(^|[^\\a-zA-Z])q?quad([^a-zA-Z]|$)' papers --include='*.tex'; then status=1; fi
if [ "${1:-all}" != papers ]; then
  for f in scripts/check_*.py scripts/check.py; do
    python3 "$f" >/dev/null || { echo "NG   $f"; status=1; }
  done
fi
[ $status = 0 ] && echo "all OK"
exit $status
