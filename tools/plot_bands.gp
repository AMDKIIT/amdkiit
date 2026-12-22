# Plot the band structure in bands.dat with gnuplot (version 5 or later).
# (TASK: BANDS with KPOINTS: PATH)
#
# Usage, in the folder of the run:
#   gnuplot -e "Evbm=4.397159" plot_bands.gp
# Evbm is the "Highest occupied (eV)" value in the output of the run.
# The picture is bands.png.
#
# What is in bands.dat
#   column 1        position along the k path, in units of 2 pi / a
#   columns 2, 3..  one band each, energy in eV, not shifted
#   "# vertex"      position, k point and label of each corner of the path

# ----- Settings. "if (!exists(..))" keeps a value given with -e. -------------
if (!exists("file")) file = "bands.dat"
if (!exists("out"))  out  = "bands.png"
if (!exists("Evbm")) Evbm = 0.0          # energy drawn as zero (eV)

set terminal pngcairo size 900,800 font ",14"
set output out

# ----- Horizontal axis: labels of the path corners ---------------------------
# awk reads the "# vertex" lines and writes the text of a "set xtics" command,
# for example:  ("L" 0.0, "G" 0.866025, "X|K" 1.866025, "G" 2.926686)
# Two corners at the same position are a break of the path and become X|K.
tics = system("awk '/^# vertex/ { x=$5; l=$9; \
  if (n && x==X[n]) { if (l != \"\") L[n]=L[n] \"|\" l } else { n++; X[n]=x; L[n]=l } } \
  END { for (i=1;i<=n;i++) printf \"%s\\\"%s\\\" %s\", (i>1 ? \", \" : \"\"), L[i], X[i] }' ".file)
eval "set xtics (".tics.")"
set grid xtics lt 1 lc rgb "gray"        # vertical line at each corner

# ----- Range and labels ------------------------------------------------------
stats file using 1 nooutput              # finds the length of the path
set xrange [STATS_min:STATS_max]
# set yrange [-5:5]                      # remove the first "#" for an energy window
set ylabel "E - E_{VBM} (eV)"
set key off

# ----- Draw ------------------------------------------------------------------
# Number of columns = 1 + number of bands. "index 0" is spin 1, "index 1" spin 2.
ncol = int(system("awk '!/^#/ && NF { print NF; exit }' ".file))
spin2 = int(system("grep -c '^# spin 2' ".file." || true"))

if (spin2) {
  plot for [i=2:ncol] file index 0 using 1:(column(i)-Evbm) with lines lw 2 lc rgb "blue", \
       for [i=2:ncol] file index 1 using 1:(column(i)-Evbm) with lines lw 2 dt 2 lc rgb "red", \
       0 with lines dt 3 lc rgb "gray40"
} else {
  plot for [i=2:ncol] file using 1:(column(i)-Evbm) with lines lw 2 lc rgb "blue", \
       0 with lines dt 3 lc rgb "gray40"
}
