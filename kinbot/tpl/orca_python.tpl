# A custom queue header may have staged a standalone script in node scratch.
base={base}
dest={destination}
if [ -n "${{SCRATCH_DIR:-}}" ] && [ "$PWD" -ef "$SCRATCH_DIR" ] &&
   [ ! "$PWD" -ef {workdir} ] && [ ! "$PWD" -ef "$dest" ] && [ -f "$base.py" ]; then
    rc=0
    python "$base.py" || rc=$?
    for file in "$base".* "$base"_*; do
        [ -f "$file" ] || continue
        [ "$file" = "$base.py" ] || mv "$file" "$dest/" || exit 1
    done
    rm -f "./$base.py"
    cd {workdir} || exit 1
    rmdir "$SCRATCH_DIR" || echo "Retained nonempty scratch directory $SCRATCH_DIR" >&2
    exit "$rc"
fi
cd {workdir} || exit 1
python {python_file} {arguments}
