#!/bin/bash

# Loop over all directories starting with 'plt'
for dir in plt*/; do
  if [ -d "$dir" ]; then
    echo "Deleting directory: $dir"
    rm -rf "$dir"
  fi
done

