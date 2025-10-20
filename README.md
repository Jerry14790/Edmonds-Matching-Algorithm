I used the same compile command as given in the example code, i.e.

g++ -std=c++11 -pedantic -Wall -Wextra -Werror-o edmonds.out *.cpp

To run the executable on a graph EXAMPLE.dmx, type

./edmonds.out ./graphs/EXAMPLE.dmx

I used the implementation of a graph in the example code, and I made Edmond's cardinality matching algorithm a member function of the class Graph. I also stored the data structures mu, phi, and rho as private member variables of the class.