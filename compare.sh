#!/bin/bash

name=$(basename "$1" | cut -d. -f1)
truth=$2
outfile=build/$name-compare.jpg

echo "Using base name: $name"
echo "Using ground truth image: $2"

build/n2hgeo $1 build/$name.png
convert -negate build/$name.png build/$name-neg.png
montage -label "input" $1 -label "lsq" build/$name.png -label "lsq (neg)" build/$name-neg.png -label "ground truth" $2 -geometry 50% $outfile

echo "Comparison file: $outfile" 
