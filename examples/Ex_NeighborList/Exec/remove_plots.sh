#!/bin/bash

# Loop over all directories starting with 'plt'
find . -type f -name plt\* -exec rm {} \;
