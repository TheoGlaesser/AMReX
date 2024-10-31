#!/bin/bash

cd ..
rm -rf _html
rm -rf _pdf
eval "$(micromamba shell hook --shell bash)"
micromamba activate student-project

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

echo "FINISHED"
