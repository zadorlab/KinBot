cd "${{PBS_O_WORKDIR:-.}}" || exit 1
python {python_file} {arguments}

