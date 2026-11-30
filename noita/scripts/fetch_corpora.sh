#!/usr/bin/env bash
# Fetch crib corpora (run from the noita/ folder). Then: PYTHONPATH=scripts python3 scripts/corp.py
set -e
mkdir -p corpora/src && cd corpora/src
[ -d kalevalagpt ] || git clone --depth 1 https://github.com/ranzuh/kalevalagpt
[ -d kal_en ] || git clone --depth 1 https://github.com/standardebooks/elias-lonnrot_the-kalevala_john-martin-crawford kal_en
[ -d Noita-UA ] || git clone --depth 1 https://github.com/Damglador/Noita-UA
