#!/usr/bin/env bash

#predef vars so no undef errors
BJKM=0
BJKD=0
COVAR=""
BFILE=""
BLKJCK=0
CS=0

while [[$# -gt 0]]; do 
    case $1 in 
        -bf | --bfile) 
            BFILE=$2
            SHIFT 2
            ;;
        -co | --covariate)
            COVAR=$2
            SHIFT 2
            ;;
        -bk | --blckjck)
            BLKJCK=1
            SHIFT 4
            ;;
        -cs | --clstr)
            CS=1
            SHIFT 2
            ;;
        -m | --replicates)
            BJKM=$2
            SHIFT 2
            ;;
        -d | --delete)
            BJKD=$3
            SHIFT 2
            ;;
    esac
done
        
gcc bjk.c -o bjk # compiling the c file

# run w/ options
./bjk "$BJKM" "$BJKD" "$BFILE" "$COVAR" "$BLKJCK" "$CS"

        