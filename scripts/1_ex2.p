set terminal post eps enh color solid "Times" 20

pend_dir="/Users/ludovicapirelli/Desktop/buw/lehre/num_methods/numsim/codes/pendulum/"
out_string="three_schemes_h_lim.eps"
t=1
h(N)=t/N
set xlabel 'h'
set ylabel 'Final energy'
set output out_string
set key top right

 p "leap_frog_h_lim.dat" u 1:4 lw 4 title 'leap frog' w p, \
"euler_h_lim.dat" u 1:4 w p lw 3 title 'euler', \
"sympl_euler_h_lim.dat" u 1:4 w p lw 3 title 'symplectic euler', \
"omelyan_h_lim.dat" u 1:4 w p lw 3 title 'omelyan'
