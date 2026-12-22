# Plot the density of states with gnuplot (version 5 or later).
# (TASK: BANDS with DOS or PDOS)
#
# Usage, in the folder of the run:
#   gnuplot plot_dos.gp                                   total DOS
#   gnuplot -e "file='PDOS.dat'" plot_dos.gp              species and shells
#   gnuplot -e "file='PDOS_atoms.dat'" plot_dos.gp        every atomic orbital
# The picture is dos.png. Another name:  -e "file='PDOS.dat'; out='pdos.png'"
#
# What is in the files
#   column 1        energy in eV, not shifted
#   other columns   states/eV per cell; their names are in the "# E(eV)" line
#   "# spin 2"      the table of the second spin starts (open-shell runs only)

# ----- Settings. "if (!exists(..))" keeps a value given with -e. -------------
if (!exists("file")) file = "DOS.dat"
if (!exists("out"))  out  = "dos.png"

set terminal pngcairo size 1000,700 font ",14"
set output out

# ----- Read the header of the file -------------------------------------------
# Highest occupied level, drawn as the zero of energy
Evbm = real(system("awk -F= '/^# Highest occupied/ { print $2; exit }' ".file))
# Column names. word(names, i-1) is the name of column i.
names = system("awk '/^# E\\(eV\\)/ { $1=\"\"; $2=\"\"; print; exit }' ".file)
spin2 = int(system("grep -c '^# spin 2' ".file." || true"))

# The last column is not drawn for DOS.dat (running number of electrons) and
# PDOS.dat (sum of the other columns).
last = words(names) + 1
lastname = word(names, words(names))
if (lastname eq "sum" || lastname eq "electrons_below_E") last = last - 1

# ----- Axes ------------------------------------------------------------------
set xlabel "E - E_{VBM} (eV)"
set ylabel "DOS (states/eV per cell)"
# set xrange [-10:5]                     # remove the first "#" for an energy window
set arrow from 0, graph 0 to 0, graph 1 nohead dt 3 lc rgb "gray40"   # E_VBM
set key outside right top noenhanced     # noenhanced: do not turn _ into a subscript

# ----- Draw ------------------------------------------------------------------
# Spin 1 ("index 0") upwards. Spin 2 ("index 1") downwards, same colours.
if (spin2) {
  set xzeroaxis lt 1 lc rgb "gray40"
  plot for [i=2:last] file index 0 using ($1-Evbm):(column(i)) with lines lw 2 lt i-1 title word(names, i-1), \
       for [i=2:last] file index 1 using ($1-Evbm):(-column(i)) with lines lw 2 lt i-1 notitle
} else {
  set yrange [0:*]
  plot for [i=2:last] file using ($1-Evbm):(column(i)) with lines lw 2 lt i-1 title word(names, i-1)
}
