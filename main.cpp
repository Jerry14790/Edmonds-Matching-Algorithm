#include <iostream>
#include <cstdlib>

#include "graph.hpp"

int main(int argc, char** argv)
{
   if (argc != 2)
   {
      std::cerr << "Wrong number of arguments. Program call: <program_name> <input_graph>" << std::endl;
      return EXIT_FAILURE;
   }

   ED::Graph graph = ED::Graph::build_graph(argv[1]);
   graph.run_edmonds_matching();
   ED::Graph max_matching = ED::Graph::build_graph_from_mu(graph.get_mu());

   std::cout << max_matching << std::endl;
   return EXIT_SUCCESS;
}
