#!/bin/bash
set -e

quarto --version

cd ..
rm -rf _html
rm -rf _pdf
eval "$(micromamba shell hook --shell bash)"
micromamba activate student-project

echo quarto --version

echo "BUILD outer webpage"
quarto render

echo "BUILD thesis as html"
cd thesis
quarto render --profile html
cd ..

echo "BUILD thesis as pdf"
cd thesis
quarto render --profile pdf
cd ..

echo "BUILD presentation"
cd presentation
quarto render
cd ..

echo "COPY Thesis.pdf to the web version"
cp _pdf/_thesis/Thesis.pdf _html/_thesis/Thesis.pdf

echo "FINISHED"
