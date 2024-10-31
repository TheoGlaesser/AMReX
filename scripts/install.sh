#!/bin/bash

cd ..

curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-$(uname)-$(uname -m).sh -b

export PATH=/root/miniforge3/bin:$PATH
conda init
conda env create -f environment.yml --prefix ./.conda-env


