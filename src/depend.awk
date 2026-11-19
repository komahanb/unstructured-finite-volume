# Writes the prerequisites of each object of the library: the module
# file of every module of src/ it uses, and every file it includes.
#
#     awk -v build=<folder> -f depend.awk <sources...>
#
# A module of src/ is named by its file, as the naming rules require,
# so the sources given are the modules known; an intrinsic module or a
# module of another library is not among them and is skipped.

BEGIN {
    for (i = 1; i < ARGC; i++) {
        name = ARGV[i]
        sub(/\.f90$/, "", name)
        known[name] = 1
    }
}

FNR == 1 {
    this = FILENAME
    sub(/\.f90$/, "", this)
}

{
    line = tolower($0)
    if (line ~ /^[ \t]*use[ \t,:]/) {
        sub(/^[ \t]*use[ \t]*/, "", line)
        sub(/^,[ \t]*(non_)?intrinsic[ \t]*/, "", line)
        sub(/^::[ \t]*/, "", line)
        if (match(line, /^[a-z0-9_]+/)) {
            used = substr(line, 1, RLENGTH)
            if ((used in known) && used != this) uses[this, used] = 1
        }
    } else if (line ~ /^[ \t]*#[ \t]*include[ \t]*"/ || line ~ /^[ \t]*include[ \t]*['"]/) {
        if (match($0, /["'][^"']+["']/)) includes[this, substr($0, RSTART + 1, RLENGTH - 2)] = 1
    }
}

END {
    for (pair in uses) {
        split(pair, part, SUBSEP)
        print build "/" part[1] ".o: " build "/" part[2] ".mod"
    }
    for (pair in includes) {
        split(pair, part, SUBSEP)
        print build "/" part[1] ".o: " part[2]
    }
}
