# Environment used on the GenomeDK cluster: R 4.4.1 container + kpower commit
# 7da30a7 (in its own library, searched first) + IQ-TREE 3.1.4. Cluster
# specific: edit the paths for another system.
#   source env_genomedk.sh; rk3 Rscript x.R
PROJ=/faststorage/project/DeiC-KU-L04
export PATH=$PROJ/shared_software/iqtree3/iqtree-3.1.4-Linux/bin:$PATH
export R_LIBS_USER=$PROJ/$USER/R/library-4.4-kpower7da30a7:$PROJ/$USER/R/library-4.4
export IQTREE_BIN=$PROJ/shared_software/iqtree3/iqtree-3.1.4-Linux/bin/iqtree3
SIF=$PROJ/shared_software/containers/r-ver_4.4.1.sif
export APPTAINERENV_PATH=$PATH   # other exported vars pass through by default
rk3() { apptainer exec "$SIF" "$@"; }
