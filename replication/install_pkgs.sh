#!/bin/bash
cd "/Coze/Drive/Principal_type/OPT_PS_检查/pkgs" || exit 1
export MAKEFLAGS=-j8
MAXROUND=${1:-3}
for round in $(seq 1 $MAXROUND); do
  prog=0
  for f in *.tar.gz; do
    pkg=$(echo "$f" | sed 's/_[^_]*\.tar\.gz$//')
    if Rscript -e "quit(status=!requireNamespace('$pkg', quietly=TRUE))" >/dev/null 2>&1; then continue; fi
    if R CMD INSTALL --no-docs "$f" > "install_${pkg}.log" 2>&1; then
      prog=$((prog+1)); echo "OK $pkg"
    fi
  done
  echo "ROUND $round installed $prog"
  [ "$prog" -eq 0 ] && break
done
echo "=== REMAINING ==="
for f in *.tar.gz; do
  pkg=$(echo "$f" | sed 's/_[^_]*\.tar\.gz$//')
  Rscript -e "quit(status=!requireNamespace('$pkg', quietly=TRUE))" >/dev/null 2>&1 || echo "MISSING $pkg"
done
