#!/bin/bash

module load perl-5.34.0-gcc-4.8.5-67vae3w
module load r-4.1.3-gcc-8.2.0-wall5zs

# === This script runs the IronThrone pipeline using the specified parameters file === #
## ! Make sure `ironthrone` directory is in the same directory as this script
##  Result will be saved in the `<id>_Results` directory

bash ./ironthrone/ironthrone_multi.sh \
    --id FRP9_GEN_$(date +"%Y_%m_%d") \
    --params ./input/params.txt
