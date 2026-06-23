#launch the gnuplot routine: gnuplot ex1.p
set terminal post eps enh color solid "Times" 20 
#choose a terminal: essentially, it means "choose a format for the output file"
#this command is needed only inside the gnuplot routine (not when you open gnuplot from the command line)

file_dir="/Users/ludovicapirelli/Desktop/buw/lehre/num_methods/numsim/codes/fewbody/" #your file directory
output_file="energy_planets.eps"
data_file="sem.dat"
set title 'Planetary system'
set output output_file
set xlabel 't'
set ylabel 'Energy'

p "sem.dat" u 1:2 w p

# p: plot
# u: using (the columns to use)
# w p: with points (points, lines, points with errorbars...)

