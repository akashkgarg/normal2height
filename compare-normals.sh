#!/bin/bash

./h2n $1 v1.png
./h2n $2 v2.png 
convert v1.png v2.png -compose minus -composite diff.png
montage -label "v1" v1.png -label "v2" v2.png -label "diff" diff.png -pointsize 20 -geometry 100% compare.png
#compare -compose src v1.png v2.png diff.png
#compare -metric PSNR v1.png v2.png diff-psnr.png
#compare -metric RMSE v1.png v2.png diff-rmse.png
