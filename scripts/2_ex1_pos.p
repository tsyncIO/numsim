#launch the gnuplot routine: gnuplot ex1.p
set terminal post eps enh color solid "Times" 20 
#choose a terminal: essentially, it means "choose a format for the output file"
#this command is needed only inside the gnuplot routine (not when you open gnuplot from the command line)

file_dir="/Users/ludovicapirelli/Desktop/buw/lehre/num_methods/numsim/codes/fewbody/" #your file directory
output_file="x_positions.eps"
data_file="sem.dat"
set title 'Planetary system'
set output output_file
set xlabel 't'
set ylabel 'q_x'

p "sem.dat" u 1:5 w p title 'Sun', "" u 1:7 w p title 'Earth', "" u 1:9 w p title 'Moon'

# p: plot
# u: using (the columns to use)
# w p: with points (points, lines, points with errorbars...)

