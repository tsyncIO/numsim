set terminal post eps enh color solid "Times" 20

pend_dir="/Users/ludovicapirelli/Desktop/buw/lehre/num_methods/numsim/codes/pendulum/"
out_string="three_schemes_three_h.eps"
t=1
h(N)=t/N
set xlabel 't'
set ylabel 'Energy'
set output out_string
set key top right

p \
keyentry w p lt 2 title 'leap frog',  \
keyentry w p lt 3 title 'euler',  \
keyentry w p lt 4 title 'symplectic euler',  \
keyentry w p lc rgb "grey" pt 3 title 'h='.sprintf("%.4f",h(50.)), \
keyentry w p lc rgb "grey" pt 5 title 'h='.sprintf("%.4f",h(80.)), \
keyentry w p lc rgb "grey" pt 7 title 'h='.sprintf("%.4f",h(100.)), \
"leap_frog_t".t."_N50" u 1:4 w p lt 2 pt 3 lw 4 notitle, \
"euler_t".t."_N50" u 1:4 w p lt 3 pt 3 lw 3 notitle, \
"sympl_euler_t".t."_N50" u 1:4 w p lt 4 pt 3 lw 3 notitle, \
"leap_frog_t".t."_N80" u 1:4 w p lt 2 pt 5 lw 4 notitle, \
"euler_t".t."_N80" u 1:4 w p lt 3 pt 5 lw 3 notitle, \
"sympl_euler_t".t."_N80" u 1:4 w p lt 4 pt 5 lw 3 notitle, \
"leap_frog_t".t."_N100" u 1:4 w p lt 2 pt 7 lw 3 notitle, \
"euler_t".t."_N100" u 1:4 w p lt 3 pt 7 lw 3 notitle, \
"sympl_euler_t".t."_N100" u 1:4 w p lt 4 pt 7 lw 3 notitle, \


