from mpi4py import MPI
import numpy as np
from pathlib import Path
from helpers import compute_del2_over_del1


comm = MPI.COMM_WORLD
pid = comm.Get_rank()
n_process = comm.Get_size()

json_file_path = "Column_Results/json_files_copy"
Analysis_type = ['GNA','GNA_Notional_Loads']

json_files = sorted(Path(json_file_path).glob("*.json"))  # sorted, so every rank gets the same list in the same order
if not json_files:
    raise FileNotFoundError(f"No JSON files were found in: {json_file_path}")

task_count = 0
for file_path in json_files:

    # Distribute the files among MPI ranks
    if task_count % n_process == pid:
        print(f"Rank {pid}: task {task_count}, file={file_path.name}")
        compute_del2_over_del1(file_path, analysis_types_list=Analysis_type)

    task_count += 1