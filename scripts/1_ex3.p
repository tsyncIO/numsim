set terminal post eps enh color solid "Times" 20

pend_dir="/Users/ludovicapirelli/Desktop/buw/lehre/num_methods/numsim/codes/pendulum/"
out_string="omelyan_h_lim.eps"
t=1
h(N)=t/N
set xlabel 't'
set ylabel 'Energy'
set output out_string

p \
"omelyan_t".t."_N50" u 1:4 w p lw 3 title 'h='.sprintf("%.4f",h(50.)), \
"omelyan_t".t."_N80" u 1:4 w p lw 3 title 'h='.sprintf("%.4f",h(80.)) , \
"omelyan_t".t."_N100" u 1:4 lw 2 w p title 'h='.sprintf("%.4f",h(100.))

