#!/bin/bash
for n in $(seq 250 50 1000); do
    echo "Calculating for Q = $n"
    docker run --rm -v "$PWD:/home/docker/work" -w /home/docker/work matthewfeickert/pythia-python -c "g++ one_point_function.cpp -I/usr/local/venv/include -L/usr/local/venv/lib -o one_point_function_$n -lpythia8 -lpthread -ldl; ./one_point_function_$n $n 100000 31 16 2 > one_point_function_out_$n.txt"
done
