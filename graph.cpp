#include "graph.hpp" // always include corresponding header first

#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>


namespace ED
{
/////////////////////////////////////////////
//! \c Node definitions
/////////////////////////////////////////////

void Node::add_neighbor(NodeId const id)
{
   _neighbors.push_back(id);
}

/////////////////////////////////////////////
//! \c Graph definitions
/////////////////////////////////////////////


void Graph::run_edmonds_matching()
{
   while (!all_outer_vertices_scanned()) // step 2 of pseudo-code
   {
      while (exists_out_of_forest_neighbor(x) || exists_outer_vertex_neighbor_with_different_bases(x)) // beginning of step 3 of pseudo-code
      {  

         if(is_out_of_forest(y))
         {
            grow();// step 4 of the pseudo-code
            continue;
         } 

         Px = set_path(x);
         Py = set_path(y);
     
         if (Px.back() != Py.back()) // Px and Py are vertex disjoint iff their last vertices differ.
         {  
            augment();// step 5 of pseudo-code
            break;
         }
         else
         {
            shrink();// step 6 of pseudo-code
         }
      }
      is_scanned[x] = true; // end of step 3 of pseudo-code
   }
}

void Graph::grow()
{
   phi[y] = x;
}

void Graph::augment()
{  
   //Augment Px
   for (size_type i = 0; i < (Px.size()-1)/2; i++)
   {
      NodeId v = Px[1+2*i];
      mu[phi[v]] = v;
      mu[v] = phi[v];
   }
   
   //Augment Py
   for (size_type i = 0; i < (Py.size()-1)/2; i++)
   {
      NodeId v = Py[1+2*i];
      mu[phi[v]] = v;
      mu[v] = phi[v];
   }

   //Augment {x,y}
   mu[x] = y;
   mu[y] = x;
   
   //reset phi, rho, and is_scanned
   for (NodeId i = 0; i < num_nodes(); i++)
   {
      phi[i] = i;
      rho[i] = i;
      is_scanned[i] = false;
   }
}

void Graph::shrink()
{  
   size_type i = 1;

   while (Px.size() - i >= 1 && Py.size() - i >= 1)
   {
      if (Px[Px.size()-i-1] == Py[Py.size()-i-1])
      {
         i++;
      } 
      else 
      {
         break;
      }
   }

   while (i > 0)
   {
      if (rho[Px[Px.size()-i]] == Px[Px.size()-i])
      {
         r = Px[Px.size()-i];
         break;
      }
      i--;
   }

   std::vector<NodeId> Px_r(Px.begin(),Px.begin()+Px.size()-i+1);
   std::vector<NodeId> Py_r(Py.begin(),Py.begin()+Py.size()-i+1);
   NodeId v;
   
   for (size_type k = 0; k < Px_r.size(); k++)
   {  
      v = Px_r[k];
      if (k%2 == 1 && rho[phi[v]]!=r)
      {
         phi[phi[v]] = v;
      }
   }

   for (size_type k = 0; k < Py_r.size()-1; k++)
   {  
      v = Py_r[k];
      if (k%2 == 1 && rho[phi[v]]!=r)
      {
         phi[phi[v]] = v;
      }
   }
   if (rho[x] != r)
   {
      phi[x] = y;
   }
   if (rho[y] != r)
   {
      phi[y] = x;
   }

   for (NodeId k = 0; k < num_nodes(); k++)
   {
      if (std::count(Px_r.begin(), Px_r.end(), rho[k]) != 0 || std::count(Py_r.begin(), Py_r.end(), rho[k]) != 0) 
      {
         rho[k] = r;
      }
   }
   Px_r.clear();
   Py_r.clear();
}


std::vector<NodeId> Graph::set_path(NodeId id)
{
   if (!is_outer_vertex(id))
   {
      throw std::invalid_argument("P(x) does not exist if x is not an outer vertex!");
   } 
   std::vector<NodeId> path;

   // the path always begins with the node itself.
   path.push_back(id);

   // note that P(x) is always an even path.
   while (mu[id] != id)
   {
      path.push_back(mu[id]);
      path.push_back(phi[mu[id]]);
      id = phi[mu[id]];
   }
   return path;
}

bool Graph::all_outer_vertices_scanned()
{
   for (NodeId i = 0; i < num_nodes(); i++)
   {
      if(is_outer_vertex(i) && is_scanned[i] == false)
      {
         x = i;
         return false;
      }
   }
   return true;
}

bool Graph::is_outer_vertex(NodeId x)
{
   return mu[x] == x || phi[mu[x]] != mu[x]; 
}
bool Graph::is_inner_vertex(NodeId x)
{
   return phi[mu[x]] == mu[x] && phi[x] != x;
}
bool Graph::is_out_of_forest(NodeId x)
{
   return mu[x] != x && phi[x] == x && phi[mu[x]] == mu[x];
}

bool Graph::exists_out_of_forest_neighbor(NodeId x)
{

   temp_neighbors = node(x).neighbors();
   for (size_type i = 0; i < node(x).degree(); i++)
   {
      if (is_out_of_forest(temp_neighbors[i]))
      {  

         y = temp_neighbors[i];
         return true;
      }
   }
   return false;
}

bool Graph::exists_outer_vertex_neighbor_with_different_bases(NodeId x)
{  

   temp_neighbors = node(x).neighbors();
   for (size_type i = 0; i < node(x).degree(); i++)
   {
      if (is_outer_vertex(temp_neighbors[i]) && rho[x] != rho[temp_neighbors[i]])
      {  
         y = temp_neighbors[i];
         return true;
      }
   }
   return false;
}

Graph Graph::build_graph(const std::string & filename)
{
   std::ifstream ifs(filename);
   if (!ifs.is_open())
   {
      throw std::runtime_error("Could not open input file.");
   }

   std::string line;

   do
   {
      if (!std::getline(ifs, line))
      {
         throw std::runtime_error("Could not find problem line in DIMACS stream.");
      }
   }
   while (line[0] == 'c');

   int num_nodes = 0;
   int num_edges = 0;

   if (line[0] == 'p')
   {
      std::stringstream stream;
      stream << line;
      std::string str;
      stream >> str >> str >> num_nodes >> num_edges;
   }
   else
   {
      throw std::runtime_error("Unexpected format of input file.");
   }

   Graph graph(num_nodes, true);
   while (std::getline(ifs, line))
   {
      if (line.empty() or line[0] != 'e')
      {
         continue;
      }
      std::stringstream stream;
      stream << line;
      char c;
      DimacsId i;
      DimacsId j;
      stream >> c >> i >> j;
      graph.add_edge(from_dimacs_id(i), from_dimacs_id(j));
   }

   return graph;
}

Graph Graph::build_graph_from_mu(std::vector<NodeId> mu)
   {
      Graph graph(mu.size(), false);
      for (NodeId i = 0; i < graph.num_nodes(); i++)
      {
         if (i < mu[i]) 
         {
            graph.add_edge(i, mu[i]);
         }
      }
      return graph;
   }

Graph::Graph(NodeId const num_nodes, bool store_special_blossom_forest){
   _nodes.resize(num_nodes); // fill _nodes with default Node objects, which have no neighbors
   _num_edges = 0;

   // Step 1 of pseudo-code
   if(store_special_blossom_forest)
   {
   for (NodeId i = 0; i < num_nodes; i++)
      {
         mu.push_back(i);
         phi.push_back(i);
         rho.push_back(i);
         is_scanned.push_back(false);
      }
   }

}

void Graph::add_edge(NodeId node1_id, NodeId node2_id)
{
   if (node1_id == node2_id)
   {
      throw std::runtime_error("ED::Graph class does not support loops!");
   }

   // minimum redundancy :-), maybe a bit overkill...
   auto impl = [this](NodeId a, NodeId b)
   {
      Node & node = _nodes.at(a);
      node.add_neighbor(b);
   };

   impl(node1_id, node2_id);
   impl(node2_id, node1_id);

   ++_num_edges;
}

std::ostream & operator<<(std::ostream & str, Graph const & graph)
{
   str << "c This encodes a graph in DIMACS format\n"
       << "p edge " << graph.num_nodes() << " " << graph.num_edges() << "\n";

   for (NodeId node_id = 0; node_id < graph.num_nodes(); ++node_id)
   {
      auto const & node = graph.node(node_id);

      for (auto const & neighbor_id : node.neighbors())
      {
         // output each edge only once
         if (node_id < neighbor_id)
         {
            str << "e " << to_dimacs_id(node_id) << " " << to_dimacs_id(neighbor_id) << "\n";
         }
      }
   }

   str << std::flush;
   return str;
}


/////////////////////////////////////////////
//! global functions
/////////////////////////////////////////////

NodeId from_dimacs_id(DimacsId const dimacs_id)
{
   if (dimacs_id == 0)
   {
      throw std::runtime_error("Invalid (0) DIMACS id.");
   }

   return static_cast<NodeId>(dimacs_id - 1);
}

DimacsId to_dimacs_id(NodeId const node_id)
{
   if (node_id == std::numeric_limits<NodeId>::max())
   {
      throw std::runtime_error("Invalid (inf) node id.");
   }

   return static_cast<DimacsId>(node_id + 1);
}

} // namespace ED
