# Cluster settings: EDIT THIS FILE for your cluster, then source it from the simulation folder.
#
# The original runs used Slurm on WashU's RIS Compute2 with an apptainer container that has R 4.x and the
# packages listed in README.md.  Two ways to provide R:
#   (a) a container: set R_SIF to the .sif image (and R_LIBRARY to an extra package folder, if any);
#   (b) an R module: leave R_SIF empty and set R_MODULE, e.g. R_MODULE=r/4.4.1.
export ACCOUNT="${ACCOUNT:-your_account}"        # sbatch --account
export PARTITION="${PARTITION:-your_partition}"  # sbatch --partition
export R_SIF="${R_SIF:-}"                        # path to an apptainer image with R and the packages
export R_LIBRARY="${R_LIBRARY:-}"                # optional extra R package library
export R_MODULE="${R_MODULE:-}"                  # used when R_SIF is empty
export APPTAINER_MODULE="${APPTAINER_MODULE:-apptainer}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # parallelism = replications, not threads
[[ -n "$R_LIBRARY" ]] && export R_LIBS_USER="$R_LIBRARY"
if [[ -n "$R_SIF" ]]; then
  module load "$APPTAINER_MODULE" 2>/dev/null || true
  Rscript() {
    ( for v in R_LIBS_USER SLURM_CPUS_PER_TASK SLURM_ARRAY_TASK_ID SLURM_JOB_ID FAST DML_K2 \
               OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS; do
        [[ -n "${!v:-}" ]] && export "APPTAINERENV_${v}=${!v}"
      done
      binds=(--bind "$PWD"); [[ -n "$R_LIBRARY" ]] && binds+=(--bind "$R_LIBRARY")
      apptainer exec --cleanenv "${binds[@]}" --pwd "$PWD" "$R_SIF" Rscript "$@" )
  }
  export -f Rscript
elif [[ -n "$R_MODULE" ]]; then
  module load "$R_MODULE"
fi
