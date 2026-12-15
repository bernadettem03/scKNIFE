"""Activity-based ligand-receptor signaling APIs."""
import sys
from pathlib import Path
from . import activity_lr, common

def run_activity_lr(activity_path,h5ad_path,interaction_db,output_dir,permutations=1000,
                    chunk_cells=512,checkpoint_every=50,skip_activity_export=True,
                    group_key="bgnmf_cell_type_zscore_celltype",patient_key="patient_id",
                    condition_key="timepoint",response_key="expansion",
                    condition_levels=None,response_level=None):
    """Compute signaling tables with resumable, label-signature-safe permutations.

    Descriptive contrasts are optional. ``condition_levels=(reference, comparison)``
    compares two values of ``condition_key`` (for example ``("Pre", "On")``);
    ``response_level`` compares one value of ``response_key`` (for example ``"E"``)
    with all other cells. Requested levels are checked before permutations start.
    Cell types without cells in a level are written as empty entries.
    """
    output_dir=Path(output_dir)
    values={"ACTIVITY_PATH":Path(activity_path),"H5AD_PATH":Path(h5ad_path),"CELLCHAT_DB_PATH":Path(interaction_db),
            "DATA_DIR":output_dir,"FIG_DIR":output_dir/"figures","LOG_DIR":output_dir/"logs",
            "GROUP_COLUMN":group_key,"PATIENT_COLUMN":patient_key,
            "SITE_COLUMN":condition_key,"METASTATIC_COLUMN":response_key}
    for module in (common,activity_lr):
        for key,value in values.items(): setattr(module,key,value)
    common.ensure_directories()
    old=sys.argv[:]
    try:
        sys.argv=["activity_lr","--permutations",str(permutations),"--chunk-cells",str(chunk_cells),"--checkpoint-every",str(checkpoint_every)]
        if skip_activity_export: sys.argv.append("--skip-activity-export")
        if condition_levels is not None:
            levels=[str(v) for v in condition_levels]
            if len(levels)!=2: raise ValueError("condition_levels must be two values: (reference, comparison)")
            sys.argv+=["--condition-levels",*levels]
        if response_level is not None: sys.argv+=["--response-level",str(response_level)]
        activity_lr.main()
    finally: sys.argv=old
    return output_dir/"run_manifest.json"

__all__=["run_activity_lr"]
