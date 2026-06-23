set terminal post eps enh color solid "Times" 20

pend_dir="/Users/ludovicapirelli/Desktop/buw/lehre/num_methods/numsim/codes/pendulum/"
out_string="three_schemes.eps"
t="1"
N="50"
set output out_string
set xlabel 't'
set ylabel 'Energy'

p \
"leap_frog_t".t."_N".N u 1:4 w p lw 4 title 'leap frog', \
"euler_t".t."_N".N u 1:4 w p lw 3 title 'euler' , \
"sympl_euler_t".t."_N".N u 1:4 lw 3 w p title 'symplectic euler'

#system(sprintf("epstopdf %s",out_string))
#system(sprintf("rm %s",out_string))
