#!/bin/bash

for((N=10;N<=100;N+=10))
do 
  ./leap_frog -t1 -N$N | tail -1 | awk -v N=$N '{print 1/N,$2,$3,$4}'
done 
