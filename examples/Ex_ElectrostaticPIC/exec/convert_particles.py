import os
import subprocess
import sys
import re
import numpy as np

amrex_dir = os.getenv("AMREX_INSTALL_DIR")
executable_dir = os.path.join(amrex_dir, 'Tools/Py_util/amrex_particles_to_vtp')
sys.path.append(executable_dir)

from amrex_particles_to_vtp import write_paraview_file_particles, read_amrex_ascii_particle_file


def get_number_list_from_files(directory, prefix):
    numbers = []
    pattern = re.compile(rf"^{re.escape(prefix)}(\d+)$")

    for filename in os.listdir(directory):
        match = pattern.match(filename)
        if match:
            numbers.append(int(match.group(1)))

    return sorted(numbers)

def convert(prefix):

    directory = os.getcwd()
    timestamps = get_number_list_from_files(directory, prefix)
    ncdata=np.array([])
    n_print = 1
    for i, timestamp in enumerate(timestamps):
        filename=prefix+"%5.5d"%(timestamp)
        if i%n_print == 0:
            print(f'processing {filename} ...')
        (ppos,npart)=read_amrex_ascii_particle_file(filename)
        write_paraview_file_particles(filename+".vtp",ppos,ncdata)
    print('finished.')


if __name__ == "__main__":
    # Example usage: python runner.py ./data target_script.py
    if len(sys.argv) != 2:
        print("Usage: python3 convert_particles.py <output_file_prefix> ")
    else:
        convert(sys.argv[1])
