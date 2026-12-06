#!/bin/bash
# lane $1 of 3
i=0
for n in 100 101 400 401 1600 1601 6400 6401 25600 25601 102400 102401; do
  for a in 0 1 2 3 4; do
    s=$(python3 -c "import math;n=$n;a=$a;s=round(a*math.sqrt(n));s+= (s+n)%2;print(s)")   # need 3n+s even
    if [ $n -le 1601 ]; then T=400; elif [ $n -le 6401 ]; then T=200; elif [ $n -le 25601 ]; then T=60; else T=15; fi
    if [ $((i%3)) -eq $1 ]; then nice -n 10 ./hamsim $n $s $T $((1000+i)); fi
    i=$((i+1))
  done
done
