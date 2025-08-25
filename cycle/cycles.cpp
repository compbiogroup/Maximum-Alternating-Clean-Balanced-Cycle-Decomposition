// #define DEBUG_CYCLEGRAPH
#include "cycles.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <numeric>
#include <sstream>
#include <vector>

#include "../misc/genome.hpp"
#include "../misc/permutation.hpp"

CycleGraph::CycleGraph(const MultiGenome &origin, const MultiGenome &target,
                       mt19937 rand_gen_init, bool unsign,
                       bool only_unitary_init)
    : only_unitary(only_unitary_init), vertices(), cycles(), indel_count(),
      rand_gen(rand_gen_init) {
  int a = max(origin.full_size() + 2 * origin.n_chrom(),
              target.full_size() + 2 * target.n_chrom());
  int b = max(origin.get_op_max(), target.get_op_max());
  op_max = max(a, b) + 1;
  int alt_cap, cap = op_max;
  op_max++;
  int v_id = 0;
  size_t beg, end;

  /* If both genomes have only one chromosome we use distinct values for the
   * caps */
  if (origin.n_chrom() == 1 && target.n_chrom() == 1) {
    alt_cap = op_max;
    op_max++;
  } else {
    alt_cap = cap;
  }

  /* Count the number of linear chromosomes in the origin and target genomes */
  int n_lin_origin = origin.num_lin();
  int n_lin_target = target.num_lin();

  /* Using gene values to label the vertices, also indicate how to update indels
   * of each vertice. Furthermore, include the black and indel edges. */
  // vertices and edges of origin and target chromosomes
  int new_chroms = n_lin_target - n_lin_origin;
  for (int sign = -1; sign <= 1; sign += 2) {
    const MultiGenome &genome = (sign == -1) ? origin : target;
    for (size_t i = 1; i <= genome.n_chrom(); ++i) {
      if (genome[i].is_linear()) {
        vertices.push_back(
            Vertex(cap, true, Cap, v_id + 1, sign * genome[i].get_ir(1)));
        vertices[v_id].indel_update = sign;
        indel_count[cap] += -sign;
        v_id++;
        // The first gene was replaced by the cap, star from 2 and end in size -
        // 1
        beg = 2;
        end = genome[i].size() - 1;
      } else {
        beg = 1;
        end = genome[i].size();
      }
      int fst_v_id = v_id;
      for (size_t j = beg; j <= end; ++j) {
        if (genome[i][j] >= 0) {
          vertices.push_back(Vertex(abs(genome[i][j]), true, Tail, v_id - 1,
                                    sign * genome[i].safe_get_ir(j - 1)));
          vertices.push_back(Vertex(abs(genome[i][j]), true, Head, v_id + 2,
                                    sign * genome[i].get_ir(j)));
        } else {
          vertices.push_back(Vertex(abs(genome[i][j]), false, Head, v_id - 1,
                                    sign * genome[i].safe_get_ir(j - 1)));
          vertices.push_back(Vertex(abs(genome[i][j]), false, Tail, v_id + 2,
                                    sign * genome[i].get_ir(j)));
        }
        vertices[v_id].indel_update = sign;
        vertices[v_id].red = v_id + 1;
        vertices[v_id + 1].indel_update = sign;
        vertices[v_id + 1].red = v_id;
        indel_count[abs(genome[i][j])] += -sign;
        v_id += 2;
      }
      if (genome[i].is_linear()) {
        vertices.push_back(
            Vertex(alt_cap, true, Cap, v_id - 1,
                   sign * genome[i].get_ir(genome[i].size() - 1)));
        vertices[v_id].indel_update = sign;
        indel_count[alt_cap] += -sign;
        v_id++;
      } else {
        /* In circular chromosomes the first and last vertices are connected by
         * a black edge */
        vertices[v_id - 1].black = fst_v_id;
        vertices[fst_v_id].black = v_id - 1;
        vertices[v_id - 1].weight = genome[i].get_ir(genome[i].size());
        vertices[fst_v_id].weight = genome[i].get_ir(genome[i].size());
      }
    }

    // Add empty chromosomes
    for (int i = 0; i < new_chroms; ++i) {
      vertices.push_back(Vertex(cap, true, Cap, v_id + 1, 0));
      vertices[v_id].indel_update = sign;
      indel_count[cap] += -sign;
      v_id++;
      vertices.push_back(Vertex(cap, true, Cap, v_id - 1, 0));
      vertices[v_id].indel_update = sign;
      indel_count[cap] += -sign;
      v_id++;
    }

    /* Save index of last vertex of origin and target genomes */
    if (sign == -1) {
      last_origin_vertex = v_id - 1;
    } else {
      last_target_vertex = v_id - 1;
    }

    new_chroms = n_lin_origin - n_lin_target;
  }

  /* Gray Edges */
  for (int i = 0; i <= last_origin_vertex; i++) {
    for (int j = last_origin_vertex + 1; j <= last_target_vertex; j++) {
      if (vertices[i].gene_val == vertices[j].gene_val &&
          (unsign || vertices[i].vtx_type == vertices[j].vtx_type)) {
        vertices[i].grays.push_back(j);
        vertices[j].grays.push_back(i);
      }
    }
  }
}

vector<Vtx_id> CycleGraph::produce_random_idxs(bool is_random) {
  vector<Vtx_id> idxs(size());
  iota(idxs.begin(), idxs.end(), 0);
  if (is_random) {
    shuffle(idxs.begin(), idxs.end(), rand_gen);
  }
  return idxs;
}

// Greed heuristic to mark indel edges, always select the largest sequence of
// indels
void CycleGraph::mark_indel_edges(bool is_random) {
  vector<Vtx_id> idxs = produce_random_idxs(is_random);

  int indel_size, indel_size_max;
  do {
    vector<Vtx_id> indel_idxs;
    vector<Vtx_id> indel_idxs_max;
    indel_size_max = 0;
    indel_size = 0;
    for (Vtx_id i : idxs) {
      bool is_indel =
          !vertices[i].is_indel && vertices[i].vtx_type != Cap &&
          indel_count[vertices[i].gene_val] * vertices[i].indel_update < 0;
      if (is_indel) {
        indel_size++;
        indel_idxs.push_back(i);
      }
      if (i == last_origin_vertex || i == size() || !is_indel) {
        if (indel_size > indel_size_max) {
          indel_size_max = indel_size;
          indel_idxs_max = indel_idxs;
        }
        indel_size = 0;
        indel_idxs.clear();
      }
    }
    for (Vtx_id i : indel_idxs_max) {
      vertices[i].is_indel = true;
      vertices[vertices[i].red].is_indel = true;
      indel_count[vertices[i].gene_val] += vertices[i].indel_update;
    }
  } while (indel_size > 0);
}

void CycleGraph::find_1_cycles(bool is_random) {
  vector<Vtx_id> idxs = produce_random_idxs(is_random);
  for (Vtx_id i : idxs) {
    get_trivial_cycle(i, is_random);
  }
}

bool check_cycles_intersect(vector<Vtx_id> c1, vector<Vtx_id> c2) {
  for (int element : c1) {
    if (std::find(c2.begin(), c2.end(), element) != c2.end()) {
      return true;
    }
  }
  return false;
}

void CycleGraph::find_2_cycles(bool is_random, vector<vector<Vtx_id>> &cycles) {
  vector<pair<vector<Vtx_id>, vector<Vtx_id>>> uptok_cycles =
      get_all_tuptok_cycles(4, 4, is_random);
  map<vector<Vtx_id>, set<vector<Vtx_id>>> graph;
  map<vector<Vtx_id>, vector<Vtx_id>> compact_cycles_to_cycles(
      uptok_cycles.begin(), uptok_cycles.end());

  for (int i = 0; i < uptok_cycles.size(); i++) {
    for (int j = i + 1; j < uptok_cycles.size(); j++) {
      if (check_cycles_intersect(uptok_cycles[i].first,
                                 uptok_cycles[j].first)) {
        // Add edge
        graph[uptok_cycles[i].first].insert(uptok_cycles[j].first);
        graph[uptok_cycles[j].first].insert(uptok_cycles[i].first);
      }
    }
  }

  // Selection of 2-cycles with the independent set problem
  // I am using an heuristic with a greed approach, which is to select the
  // vertex (2-cycle) with the maximum degree and remove it from the graph.
  while (!graph.empty()) {
    int max_degree = 0;
    vector<Vtx_id> two_cycle = graph.begin()->first;
    for (const auto &v : graph) {
      if (max_degree < v.second.size()) {
        max_degree = v.second.size();
        two_cycle = v.first;
      }
    }
    graph.erase(two_cycle);
    for (auto &v : graph) {
      v.second.erase(two_cycle);
    }
    cycles.push_back(compact_cycles_to_cycles[two_cycle]);
  }
}

void CycleGraph::find_upto3_cycles(bool is_random,
                                   vector<vector<Vtx_id>> &cycles) {
  vector<pair<vector<Vtx_id>, vector<Vtx_id>>> uptok_cycles =
      get_all_tuptok_cycles(4, 6, is_random);
  map<vector<Vtx_id>, vector<Vtx_id>> compact_cycles_to_cycles(
      uptok_cycles.begin(), uptok_cycles.end());

  // Selection of upto3-cycles with the set packing problem
  // I am using an heuristic with a greed approach, which is to select the
  // set (upto3-cycle) with the maximum size from the remaining sets.
  while (!uptok_cycles.empty()) {
    int max_size = 0;
    vector<Vtx_id> threep_cycle = uptok_cycles.front().first;
    for (const auto &s : uptok_cycles) {
      if (max_size < s.first.size()) {
        max_size = s.first.size();
        threep_cycle = s.first;
      }
    }
    uptok_cycles.erase(std::remove_if(uptok_cycles.begin(), uptok_cycles.end(),
                                      [threep_cycle](const auto &s) {
                                        return check_cycles_intersect(
                                            s.first, threep_cycle);
                                      }),
                       uptok_cycles.end());
    cycles.push_back(compact_cycles_to_cycles[threep_cycle]);
  }
}

vector<Vtx_id> CycleGraph::get_neighbors(Vtx_id v, bool is_random) {
  vector<Vtx_id> neigs;
  if (vertices[v].fix_gray != NO_EDGE) {
    neigs.push_back(vertices[v].fix_gray);
  } else if (!vertices[v].is_indel) {
    for (Vtx_id u : vertices[v].grays) {
      if (vertices[u].fix_gray == NO_EDGE && !vertices[u].is_indel) {
        neigs.push_back(u);
      }
    }
    if (is_random) {
      shuffle(neigs.begin(), neigs.end(), rand_gen);
    }
  }
  return neigs;
}

void CycleGraph::decompose(bool is_random, string dec_algo) {
  if (dec_algo == "bfs") {
    this->decompose_with_bfs(is_random);
  } else if (dec_algo == "1c2c3c") {
    this->decompose_1c_2c_3c(is_random);
  } else if (dec_algo == "map") {
    this->decompose_random_map(is_random);
  } else {
    throw runtime_error("Unknown decomposition algorithm: " + dec_algo);
  }
}

void CycleGraph::decompose_1c_2c_3c(bool is_random) {
  this->mark_indel_edges(is_random);
  this->find_1_cycles(is_random);
  vector<vector<Vtx_id>> two_cycles;
  vector<vector<Vtx_id>> upto3_cycles;
  this->find_2_cycles(is_random, two_cycles);
  this->find_upto3_cycles(is_random, upto3_cycles);
  for (const auto &cycle :
       (two_cycles.size() >= upto3_cycles.size()) ? two_cycles : upto3_cycles) {
    add_cycle(cycle);
  }
  /* Finish the decomposition with random maps */
  this->decompose_random_map(is_random);
}

/* Decompose the graph by using a random assignment of the genes */
void CycleGraph::decompose_random_map(bool is_random) {
  Vtx_id headtailcorresp_v, headtailcorresp_u;

  for (int v = 0; v <= last_origin_vertex; v++) {
    /* Skip vertices marked as indels */
    if (vertices[v].is_indel) {
      continue;
    }
    vector<Vtx_id> neigs = get_neighbors(v, is_random);
    /* If there are no neighbors than this character will have no correspondent,
     * so we live it to be eliminated by an indel. */
    if (neigs.empty()) {
      continue;
    }
    Vtx_id u = neigs.front();
    vertices[v].fix_gray = u;
    vertices[u].fix_gray = v;
    if (vertices[v].vtx_type != Cap) {
      headtailcorresp_v = vertices[v].red;
      headtailcorresp_u = vertices[u].red;
      assert(vertices[headtailcorresp_u].fix_gray == NO_EDGE ||
             vertices[headtailcorresp_u].fix_gray == headtailcorresp_v);
      assert(vertices[headtailcorresp_v].fix_gray == NO_EDGE ||
             vertices[headtailcorresp_v].fix_gray == headtailcorresp_u);
      vertices[headtailcorresp_v].fix_gray = headtailcorresp_u;
      vertices[headtailcorresp_u].fix_gray = headtailcorresp_v;
      v++;
    }
  }
  this->decompose_with_bfs(true);
}

/* Decompose the remaning graph */
/* TODO: Think about how the weights affect indels in the bfs */
void CycleGraph::decompose_with_bfs(bool is_random) {
  vector<Vtx_id> idxs = produce_random_idxs(is_random);
  if (only_unitary) {
    for (Vtx_id i : idxs) {
      get_trivial_cycle(i, is_random);
    }
  }
  for (Vtx_id i : idxs) {
    bfs(i, is_random);
  }
}

void CycleGraph::get_trivial_cycle(Vtx_id start, bool is_random) {
  vector<Vtx_id> cycle;
  Vtx_id b1 = vertices[start].black;
  Vtx_id b1_ = b1;
  map<Gene, int> indel_count = this->indel_count;

  if (vertices[start].in_cycle)
    return;

  vector<Vtx_id> neigs = get_neighbors(b1_, is_random);

  for (Vtx_id g1 : neigs) {
    if (vertices[g1].in_cycle) {
      continue;
    }
    Vtx_id b2 = vertices[g1].black;
    Vtx_id b2_ = b2;

    vector<Vtx_id> neigs2 = get_neighbors(b2_, is_random);
    for (Vtx_id g2 : neigs2) {
      if (vertices[g2].in_cycle) {
        continue;
      }
      if (g2 == start && vertices[b1].weight + vertices[b2].weight == 0) {
        cycle.resize(0);
        cycle.push_back(start);
        cycle.push_back(b1);
        cycle.push_back(g1);
        cycle.push_back(b2);
      }
    }
  }

  if (cycle.size() > 0) {
    add_cycle(cycle);
  }
}

/* Follow indel edges from the last entry of queue and add all vertices reached
 * to the queue */
void CycleGraph::follow_indel_edge(set<Vtx_id> &vizited_in_level,
                                   vector<unique_ptr<QEntry>> &q,
                                   unique_ptr<QEntry> &entry) {
  Vtx_id v = vertices[entry->vtx].black;
  /* For debug purposes */
  // cout << v << " " << (vertices[v].fix_gray == NO_EDGE) << " "
  //      << (vertices[v].vtx_type != Cap) << " "
  //      << (!vertices[vertices[v].red].in_cycle) << endl;
  /* Stop at a fixed gray edge at the end of the chromosome (linear or
   * circular), or if the red neighbor is in a cycle */
  /* TODO: See how to consider the fact that more red edges is better (maybe
   * starting by changing this if to a while and adding the commented
   * follow_indel_edge in the next function. Also I may need to add some
   * condition to stop in the end of a circular chromosome) If I change this I
   * have to remember to describe on the dissertation. */
  if (vertices[v].fix_gray == NO_EDGE && vertices[v].vtx_type != Cap &&
      !vertices[vertices[v].red].in_cycle) {
    Vtx_id u = vertices[v].red;
    /* Check if we have an indel available and if the vertex has not been
     * visited (there is a special excepion for circular genomes of size one,
     * where the vertex is already visited). */
    if ((entry->indel_count[vertices[u].gene_val] * vertices[u].indel_update <
             0 ||
         vertices[v].is_indel) &&
        (entry->not_yet_visited(vizited_in_level, u) ||
         vertices[v].red == vertices[v].black)) {
      q.push_back(make_unique<QEntry>(v, u, entry->fixed, entry->vizited,
                                      entry->indel_count));
      /* entry->indel_count[vertices[u].gene_val] += vertices[u].indel_update;
       */ // Add this with the while
      vizited_in_level.insert(u);
      /* } else { */ // Add this with the while
      /* break; */
    }
    /* v = vertices[u].black; */
  }
}

void print_queue(const vector<unique_ptr<QEntry>> &q, int pos) {
  cout << "Queue: ";
  for (size_t i = pos; i < q.size(); ++i) {
    cout << q[pos]->vtx << " ";
  }
  cout << endl;
}

void CycleGraph::bfs(Vtx_id start, bool is_random) {
  unique_ptr<QEntry> entry;
  vector<unique_ptr<QEntry>> q1;
  vector<unique_ptr<QEntry>> q2;
  set<Vtx_id> vizited_in_level;
  Vtx_id headtailcorresp_v, headtailcorresp_u;
  size_t pos = 0;

  if (vertices[start].in_cycle)
    return;

  q1.push_back(make_unique<QEntry>(start, this->indel_count));
  vizited_in_level.insert(start);
  /* follow_indel_edge(vizited_in_level, q1, q1.back()); */
#ifdef DEBUG_CYCLEGRAPH
  cout << *this << endl;
#endif

  do {
    entry = std::move(q1[pos]);
    pos++;
#ifdef DEBUG_CYCLEGRAPH
    cout << "current entry vtx: " << entry->vtx << endl;
    cout << "q1: ";
    print_queue(q1, pos);
#endif

    Vtx_id v = vertices[entry->vtx].black;

    /* Follow each gray edge */
    vector<Vtx_id> neigs;
    auto vu = entry->fixed.find(v);
    if (vu != entry->fixed.end()) {
      neigs.push_back(vu->second);
    } else {
      neigs = get_neighbors(v, is_random);
    }

    vector<Vtx_id> notDone;
    for (Vtx_id u : neigs) {
      auto uv = entry->fixed.find(u);
      if ((uv == entry->fixed.end() || uv->second == v) &&
          !vertices[u].in_cycle &&
          entry->not_yet_visited(vizited_in_level, u)) {
        notDone.push_back(u);
      }
    }

    // if v doest have a fixed gray edge and is not a cap vertex
    if (vertices[v].fix_gray == NO_EDGE && vertices[v].vtx_type != Cap) {
      for (Vtx_id u : notDone) {
        headtailcorresp_v = vertices[v].red;
        headtailcorresp_u = vertices[u].red;
        q2.push_back(make_unique<QEntry>(v, u, headtailcorresp_v,
                                         headtailcorresp_u, entry->fixed,
                                         entry->vizited, entry->indel_count));
        vizited_in_level.insert(u);
        /* follow_indel_edge(vizited_in_level, q2, q2.back()); */
      }
    } else {
      for (Vtx_id u : notDone) {
        q2.push_back(make_unique<QEntry>(v, u, entry->fixed, entry->vizited,
                                         entry->indel_count));
        vizited_in_level.insert(u);
        /* follow_indel_edge(vizited_in_level, q2, q2.back()); */
      }
    }

    follow_indel_edge(vizited_in_level, q2, entry);

#ifdef DEBUG_CYCLEGRAPH
    cout << "q2: ";
    print_queue(q2, 0);
#endif
    if (pos == q1.size()) {
      q1.clear();
      for (unique_ptr<QEntry> &e : q2) {
        q1.push_back(std::move(e));
      }
      if (is_random) {
        shuffle(q1.begin(), q1.end(), rand_gen);
      }
      q2.clear();
      vizited_in_level.clear();
      pos = 0;
    }

  } while (q1[pos]->vtx != start);

  /* Find balanced cycle in level if it exists */
  vector<Vtx_id> cycle;
  for (; pos < q1.size(); pos++) {
    if (q1[pos]->vtx == start) {
      entry = std::move(q1[pos]);
      cycle.clear();
      Vtx_id u, v;
      int weight = 0;
      v = start;
      do {
        u = vertices[v].black;
        cycle.push_back(v);
        cycle.push_back(u);
        v = entry->fixed[u];
        if (v != vertices[u].red) {
          weight += vertices[v].weight;
        }
      } while (v != start);
      if (weight == 0) {
        break;
      }
    }
  }

  /* Add the balanced cycle, if there is none take any cycle in level */
  /* TODO: test if there is a way of looking for balanced cycles of other
   * sizes as well */
  add_cycle(cycle);
}

string CycleGraph::show_cycles() const {
  ostringstream ss;

  ss << '[';
  for (size_t i = 0; i < cycles.size(); ++i) {
    Vtx_id v = get<2>(cycles[i]);
    ss << '[' << v;
    v = vertices[v].black;
    ss << "," << v;
    v = vertices[v].is_indel ? vertices[v].red : vertices[v].fix_gray;
    while (v != get<2>(cycles[i])) {
      ss << "," << v;
      v = vertices[v].black;
      ss << "," << v;
      v = vertices[v].is_indel ? vertices[v].red : vertices[v].fix_gray;
    }
    ss << ']';
    if (i != cycles.size() - 1)
      ss << ',';
  }
  ss << ']';

  return ss.str();
}

void CycleGraph::read_cycles(string str) {
  string str_cycle, str_el;
  vector<Vtx_id> cycle;

  /* Remove '[[' and ']]'. */
  str = str.substr(2, str.size() - 4);

  /* Read each cycle. */
  string delimiter = "],[";
  while (not str.empty()) {
    size_t idx = str.find(delimiter);
    if (idx != str.npos) {
      str_cycle = str.substr(0, idx);
      str.erase(0, idx + delimiter.length());
    } else {
      str_cycle = str;
      str = "";
    }

    /* Read each element. */
    cycle.clear();
    stringstream ss(str_cycle);
    while (getline(ss, str_el, ',')) {
      cycle.push_back(stoi(str_el));
    }

    add_cycle(cycle);
  }
}

void CycleGraph::make_assignment() {
  int val = 1;
  for (size_t i = last_origin_vertex + 1; i <= last_target_vertex; ++i) {
    if (vertices[i].is_indel) {
      vertices[i].gene_val = 0;
    } else {
      vertices[i].gene_val = val;
      if (vertices[i].vtx_type == Cap || vertices[i].red < i) {
        val++;
      }
    }
  }
  for (size_t i = 0; i <= last_origin_vertex; ++i) {
    if (vertices[i].is_indel) {
      vertices[i].gene_val = 0;
      vertices[i].sign_positive = true;
    } else {
      vertices[i].gene_val = vertices[vertices[i].fix_gray].gene_val;
      vertices[i].sign_positive = (vertices[vertices[i].fix_gray].sign_positive)
                                      ? vertices[i].sign_positive
                                      : !vertices[i].sign_positive;
    }
  }
  for (size_t i = last_origin_vertex + 1; i <= last_target_vertex; ++i) {
    vertices[i].sign_positive = true;
  }
}

Genea vertex_to_gene(Vertex v) {
  return Genea(((v.sign_positive) ? 1 : -1) * v.gene_val, v.is_indel);
}

/* TODO: Verify if genes to be deleted or added should be included in the genome
 */
MultiGenomePair CycleGraph::get_genomes() const {
  MultiGenomePair data;
  vector<pair<bool, vector<Genea>>> gss;
  vector<vector<IR>> irss;

  for (size_t i = 0; i <= last_target_vertex;) {
    if (vertices[i].vtx_type == Cap) {
      gss.push_back(pair<bool, vector<Genea>>(false, vector<Genea>()));
      irss.push_back(vector<IR>());
      assert(!vertices[i].is_indel);
      gss.back().second.push_back(vertex_to_gene(vertices[i]));
      i++;
      while (vertices[i].vtx_type != Cap) {
        gss.back().second.push_back(vertex_to_gene(vertices[i]));
        irss.back().push_back(vertices[i].weight);
        if (vertices[i].is_indel) {
          while (vertices[i].is_indel) {
            i += 2;
          }
        } else {
          i += 2;
        }
      }
      assert(!vertices[i].is_indel);
      gss.back().second.push_back(vertex_to_gene(vertices[i]));
      irss.back().push_back(vertices[i].weight);
      i++;
    } else {
      gss.push_back(pair<bool, vector<Genea>>(true, vector<Genea>()));
      irss.push_back(vector<IR>());
      while (i <= last_target_vertex) {
        gss.back().second.push_back(vertex_to_gene(vertices[i]));
        irss.back().push_back(vertices[i].weight);
        if (vertices[i + 1].black <= i) {
          i += 2;
          break;
        }
        if (vertices[i].is_indel) {
          while (i <= last_target_vertex && vertices[i].is_indel &&
                 vertices[i + 1].black > i) {
            i += 2;
          }
        } else {
          i += 2;
        }
      }
    }

    if (i == last_origin_vertex + 1) {
      data.g = make_unique<MultiGenome>(gss, irss);
      gss.clear();
      irss.clear();
    }
    if (i == last_target_vertex + 1) {
      data.h = make_unique<MultiGenome>(gss, irss);
    }
  }

  return data;
}

PermsIrs CycleGraph::get_perms() const {
  PermsIrs perms_irs;

  MultiGenomePair data = get_genomes();
  if (data.g->n_chrom() != 1 || data.h->n_chrom() != 1) {
    throw runtime_error("get_perms can only be used if the cycle was produce "
                        "from single chromosomes.");
  }

  perms_irs.s_n = (*data.g)[1].size();
  perms_irs.s_n = (*data.h)[1].size();
  perms_irs.s = (int *)malloc(perms_irs.s_n * sizeof(int));
  perms_irs.s_ir = (int *)malloc((perms_irs.s_n - 1) * sizeof(int));
  perms_irs.p = (int *)malloc(perms_irs.p_n * sizeof(int));
  perms_irs.p_ir = (int *)malloc((perms_irs.p_n - 1) * sizeof(int));

  for (int i = 1; i <= perms_irs.s_n; i++) {
    perms_irs.s[i] = (*data.g)[1][i];
  }
  for (int i = 1; i < perms_irs.s_n; i++) {
    perms_irs.s[i] = (*data.g)[1].get_ir(i);
  }
  for (int i = 1; i <= perms_irs.p_n; i++) {
    perms_irs.p[i] = (*data.h)[1][i];
  }
  for (int i = 1; i < perms_irs.p_n; i++) {
    perms_irs.p[i] = (*data.h)[1].get_ir(i);
  }

  return perms_irs;
}

PermsIrs flip_perms_irs(PermsIrs perms_irs) {
  PermsIrs perms_irs_flip;
  perms_irs_flip.s = perms_irs.p;
  perms_irs_flip.p = perms_irs.s;
  perms_irs_flip.s_ir = perms_irs.p_ir;
  perms_irs_flip.p_ir = perms_irs.s_ir;
  perms_irs_flip.s_n = perms_irs.p_n;
  perms_irs_flip.p_n = perms_irs.s_n;
  return perms_irs_flip;
}

/* TODO: change function so it does not need to create a Permutation
 * (which needs non unitary cycles), after that remove the bfs from the
 * decomposition when only_unitary is true. */
CommonPartition CycleGraph::get_part(bool allow_rev) const {
  PermsIrs perms_irs = get_perms();
  Permutation pi_s(perms_irs, rand_gen);
  CommonPartition cp;

  for (size_t i = 1; i < pi_s.size(); ++i) {
    Gene a = pi_s[i];
    if (pi_s.breakpoint(a, allow_rev)) {
      cp.breaks_s.push_back(i);
    }
  }

  Permutation pi_p(flip_perms_irs(perms_irs), rand_gen);

  for (size_t i = 1; i < pi_p.size(); ++i) {
    Gene a = pi_p[i];
    if (pi_p.breakpoint(a, allow_rev)) {
      cp.breaks_p.push_back(i);
    }
  }

  return cp;
}

void CycleGraph::serialize(ostream &os) const {
  for (size_t i = 0; i <= last_target_vertex; ++i) {
    os << i << "(" << (vertices[i].sign_positive ? "+" : "-")
       << vertices[i].gene_val << "," << vertices[i].black << ","
       << vertices[i].weight << "," << (vertices[i].in_cycle ? "o" : "_")
       << ",";
    switch (vertices[i].vtx_type) {
    case Head:
      os << "H";
      break;
    case Tail:
      os << "T";
      break;
    case Cap:
      os << "C";
      break;
    }
    os << "|[";
    if (vertices[i].is_indel) {
      os << "!!" << vertices[i].red;
    } else if (vertices[i].fix_gray == NO_EDGE) {
      for (auto gray : vertices[i].grays) {
        os << gray << ",";
      }
      os << "!" << vertices[i].red;
    } else {
      os << "*" << vertices[i].fix_gray;
    }
    os << "])"
       << " ";
    if (int(i) == last_origin_vertex)
      os << endl;
  }
}

ostream &operator<<(std::ostream &os, const CycleGraph &cg) {
  cg.serialize(os);
  return os;
}

ostream &operator<<(ostream &os, const Run &r) {
  os << r.genome << r.fst_gene << ":";
  for (Gene a : r.genes_to_add) {
    os << " " << a;
  }
  cout << endl;
  return os;
}

void CycleGraph::rem_cycle(tuple<size_t, int, Vtx_id> c) {
  Vtx_id headtailcorresp_v, headtailcorresp_u;
  Vtx_id i = get<2>(c);

  indel_potation -= cycle_potation(i);
  vector<Vtx_id> cycle = get_cycle(i);

  if (cycle_weight(i) == 0) {
    balanced_cycles--;
    if (cycle.size() == 4) {
      unitary_balanced_cycles--;
    }
  }

  if (is_divergent(i)) {
    divergent_cycles--;
    if (cycle_weight(i) <= 0) {
      divergent_balanced_or_neg_cycles--;
    }
  }

  assert(cycle.size() % 2 == 0);
  for (size_t i = 0; i < cycle.size(); ++i) {
    Vtx_id v = cycle[i];
    assert(vertices[v].in_cycle);
    vertices[v].in_cycle = false;
    if (i % 2 == 1) {
      Vtx_id u = (i == cycle.size() - 1) ? cycle[0] : cycle[i + 1];
      if (vertices[v].is_indel) {
        vertices[v].is_indel = false;
        vertices[u].is_indel = false;
        this->indel_count[vertices[v].gene_val] -= vertices[v].indel_update;
      } else if (vertices[v].vtx_type == Cap) {
        assert(vertices[v].fix_gray != NO_EDGE);
        assert(vertices[u].fix_gray != NO_EDGE);
        vertices[v].fix_gray = NO_EDGE;
        vertices[u].fix_gray = NO_EDGE;
      } else {
        headtailcorresp_v = vertices[v].red;
        headtailcorresp_u = vertices[u].red;
        if (not vertices[headtailcorresp_v].in_cycle &&
            not vertices[headtailcorresp_u].in_cycle) {
          assert(vertices[v].fix_gray != NO_EDGE);
          assert(vertices[u].fix_gray != NO_EDGE);
          assert(vertices[headtailcorresp_v].fix_gray != NO_EDGE);
          assert(vertices[headtailcorresp_u].fix_gray != NO_EDGE);
          vertices[v].fix_gray = NO_EDGE;
          vertices[u].fix_gray = NO_EDGE;
          vertices[headtailcorresp_v].fix_gray = NO_EDGE;
          vertices[headtailcorresp_u].fix_gray = NO_EDGE;
        }
      }
    }
  }
  cycles.erase(find(cycles.begin(), cycles.end(), c));
}

bool CycleGraph::check_cycle(vector<Vtx_id> cycle) {
  for (size_t i = 0; i < cycle.size(); ++i) {
    Vtx_id v = cycle[i];
    if (vertices[v].in_cycle)
      return false;
    if (i % 2 == 1) {
      Vtx_id u = (i == cycle.size() - 1) ? cycle[0] : cycle[i + 1];
      if (vertices[v].is_indel) {
        if (vertices[v].red != u)
          return false;
      } else if (vertices[v].fix_gray != NO_EDGE) {
        if (vertices[v].fix_gray != u)
          return false;
      } else if (vertices[u].fix_gray != NO_EDGE) {
        return false;
      }
    }
  }
  return true;
}

void CycleGraph::add_cycle(vector<Vtx_id> cycle) {
  Vtx_id headtailcorresp_v, headtailcorresp_u;

  assert(cycle.size() % 2 == 0);
  for (size_t i = 0; i < cycle.size(); ++i) {
    Vtx_id v = cycle[i];
    assert(not vertices[v].in_cycle);
    vertices[v].in_cycle = true;
    if (i % 2 == 1 && vertices[v].fix_gray == NO_EDGE) {
      Vtx_id u = (i == cycle.size() - 1) ? cycle[0] : cycle[i + 1];
      if (u == vertices[v].red) {
        vertices[v].is_indel = true;
        vertices[u].is_indel = true;
        this->indel_count[vertices[v].gene_val] += vertices[v].indel_update;
      } else {
        if (vertices[u].fix_gray == NO_EDGE) {
          vertices[v].fix_gray = u;
          vertices[u].fix_gray = v;
          if (vertices[v].vtx_type != Cap) {
            headtailcorresp_v = vertices[v].red;
            headtailcorresp_u = vertices[u].red;
            assert(vertices[headtailcorresp_u].fix_gray == NO_EDGE);
            assert(vertices[headtailcorresp_v].fix_gray == NO_EDGE);
            vertices[headtailcorresp_v].fix_gray = headtailcorresp_u;
            vertices[headtailcorresp_u].fix_gray = headtailcorresp_v;
          }
        } else {
          if (vertices[u].fix_gray != v || vertices[v].fix_gray != u) {
            throw runtime_error(
                "Atempting to add a cycle with gray edge (" + to_string(v) +
                " <-> " + to_string(u) + ") distinct from the fixed one (" +
                to_string(v) + " <-> " + to_string(vertices[v].fix_gray) +
                " or " + to_string(u) + " <-> " +
                to_string(vertices[u].fix_gray) + ").");
          }
        }
      }
    }
  }
  int pot = cycle_potation(cycle[0]);
  int weight = cycle_weight(cycle[0]);
  cycles.push_back(make_cycle(cycle, weight, pot));

  indel_potation += pot;
  if (weight == 0) {
    balanced_cycles++;
    if (cycle.size() == 4) {
      unitary_balanced_cycles++;
    }
  }

  if (is_divergent(cycle[0])) {
    divergent_cycles++;
    if (weight <= 0) {
      divergent_balanced_or_neg_cycles++;
    }
  }
}

void CycleGraph::check_and_add_cycle(vector<Vtx_id> cycle) {
  if (check_cycle(cycle)) {
    add_cycle(cycle);
  }
}

vector<Vtx_id> CycleGraph::get_cycle(Vtx_id i) const {
  vector<Vtx_id> cycle;

  Vtx_id v = i;
  cycle.push_back(v);
  v = vertices[v].black;
  cycle.push_back(v);
  v = vertices[v].is_indel ? vertices[v].red : vertices[v].fix_gray;
  while (v != cycle[0]) {
    cycle.push_back(v);
    v = vertices[v].black;
    cycle.push_back(v);
    v = vertices[v].is_indel ? vertices[v].red : vertices[v].fix_gray;
  }

  return cycle;
}

int CycleGraph::is_divergent(Vtx_id i) const {
  bool ans = false;
  int flips = 0;
  int count = 0;
  bool dir = i < vertices[i].black;

  Vtx_id v = i;
  int end = v;
  do {
    if (dir != (v < vertices[v].black)) {
      flips += 1;
      if (flips == 1) {
        end = v;
      }
      if (flips >= 3) {
        ans = true;
      }
    }
    if (flips == 1) {
      count += 1;
    }
    if (flips == 2) {
      count -= 1;
    }

    v = vertices[v].black;
    if (vertices[v].is_indel) {
      v = vertices[v].red;
    } else {
      v = vertices[v].fix_gray;
    }
  } while (v != end && !ans);

  if (ans || count != 0)
    return true;
  else
    return false;
}

int CycleGraph::cycle_weight(Vtx_id i) const {
  int weight = 0;

  Vtx_id v = i;
  do {
    v = vertices[v].black;
    if (vertices[v].is_indel) {
      v = vertices[v].red;
    } else {
      v = vertices[v].fix_gray;
      weight += vertices[v].weight;
    }
  } while (v != i);

  return weight;
}

int CycleGraph::cycle_potation(int i) const {
  int runs = 0;
  int first_state = 0, last_state = 0, state = 0;

  Vtx_id v = i;
  do {
    v = vertices[v].black;
    if (vertices[v].is_indel) {
      state = vertices[v].indel_update;
      if (last_state != state) {
        if (last_state != 0) {
          runs++;
        } else {
          first_state = state;
        }
        last_state = state;
      }
      v = vertices[v].red;
    } else {
      v = vertices[v].fix_gray;
    }
  } while (v != i);
  if (last_state != 0 && (last_state != first_state || runs == 0)) {
    runs++;
  }

  if (runs == 0) {
    return 0;
  } else {
    return ceil((runs + 1) / 2.0);
  }
}

Run CycleGraph::cycle_run(int i) const {
  Run run;
  int run_state = 0,
      state = 0; // States indicate if a run is a insertion or a deletion run
  Vtx_id v = i;

  // Find one end of the run
  int first_end = -1;
  do {
    v = vertices[v].black;
    if (vertices[v].is_indel) {
      state = vertices[v].indel_update;
      if (run_state != state) {
        if (run_state == 0) {
          run_state = state;
        } else {
          first_end = v;
          break;
        }
      }
      v = vertices[v].red;
    } else {
      v = vertices[v].fix_gray;
    }
  } while (v != i);

  if (run_state == 0)
    return run; // No run on the cycle

  bool revert = false;
  if (first_end == -1) { // single run
    while (vertices[v].indel_update == run_state) {
      v = vertices[v].black;
      if (vertices[v].is_indel) {
        v = vertices[v].red;
      } else {
        v = vertices[v].fix_gray;
      }
    }
    first_end = v;
  }

  // Get insertion position and check if the list of insertions must be
  // inverted
  assert(vertices[first_end].indel_update != run_state);
  if (first_end > vertices[first_end].black) {
    run.fst_gene = vertices[vertices[v].black].gene_val;
  } else {
    run.fst_gene = vertices[v].gene_val;
    revert = true;
  }

  // Get genome where the insertion will occur
  if (run_state == -1) {
    run.genome = 'H';
  } else {
    run.genome = 'G';
  }

  // Get genes to insert
  v = first_end;
  do {
    v = vertices[v].black;
    if (vertices[v].is_indel) {
      state = vertices[v].indel_update;
      if (run_state != state) {
        break;
      }

      if (vertices[v].sign_positive == (v < vertices[v].red)) {
        run.genes_to_add.push_back(vertices[v].gene_val);
      } else {
        run.genes_to_add.push_back(-vertices[v].gene_val);
      }

      v = vertices[v].red;
    } else {
      v = vertices[v].fix_gray;
    }
  } while (v != first_end);

  if (revert) {
    reverse(run.genes_to_add.begin(), run.genes_to_add.end());
    for (int i = 0; i < int(run.genes_to_add.size()); i++) {
      run.genes_to_add[i] = -run.genes_to_add[i];
    }
  }

  return run;
}

/* Get cycles with between t and k black edges, counting black edges connected
 * with indel edges as only one. The return is a vector of pair representing
 * each cycle. The first element of the pair is a representation with one vertex
 * per edge, and the second element is the full representation with all vertices
 * of the cycle. */
vector<pair<vector<Vtx_id>, vector<Vtx_id>>>
CycleGraph::get_all_tuptok_cycles(int t, int k, bool is_random) {
  vector<pair<vector<Vtx_id>, vector<Vtx_id>>> tuptok_cycles;
  vector<Vtx_id> cycle_compact;
  vector<vector<Vtx_id>> edges;
  vector<Vtx_id> idxs = produce_random_idxs(is_random);

  for (Vtx_id i : idxs) {
    if (vertices[i].black < i && !vertices[i].is_indel) {
      get_tuptok_cycle(i, NO_EDGE, t, k, cycle_compact, edges, tuptok_cycles,
                       is_random);
    }
  }

  return tuptok_cycles;
}

/* Find next vertex in the cycle that is not an indel. If all vertices are
 * indels returns v. */
Vtx_id CycleGraph::next_noindel(Vtx_id v, vector<Vtx_id> &vs) const {
  Vtx_id next = vertices[v].black;
  vs.push_back(next);
  while (vertices[next].is_indel && vertices[next].red != v) {
    Vtx_id r = vertices[next].red;
    vs.push_back(r);
    next = vertices[r].black;
    vs.push_back(next);
  }
  return next;
}

/* Recursive function to find all cycles with 2 up to k remaining black edges
 * (combined with indel edges) starting at vertex start and currently at vertex
 * v. */
void CycleGraph::get_tuptok_cycle(
    Vtx_id start, Vtx_id v, int t, int k, vector<Vtx_id> &cycle_compact,
    vector<vector<Vtx_id>> &edges,
    vector<pair<vector<Vtx_id>, vector<Vtx_id>>> &tuptok_cycles,
    bool is_random) {

  if (vertices[v].in_cycle) {
    return; // Already in a cycle
  }

  if (v == NO_EDGE) {
    v = start;
  } else {
    if (v > start) {
      return; // Avoid cycles with vertices after the start vertex
    }
    if (v == start) {
      if (cycle_compact.size() >= t) {
        vector<Vtx_id> cycles;
        for (const auto &e : edges) {
          cycles.insert(cycles.end(), e.begin(), e.end());
        }
        tuptok_cycles.push_back(
            pair<vector<Vtx_id>, vector<Vtx_id>>(cycle_compact, cycles));
      }
      return;
    }
  }
  if (k == 0) {
    return;
  }

  vector<Vtx_id> edge_vs;
  edge_vs.push_back(v);
  Vtx_id b = next_noindel(v, edge_vs);
  if (v == b)
    return;

  cycle_compact.push_back(max(b, v));
  edges.push_back(edge_vs);
  vector<Vtx_id> neigs = get_neighbors(b, is_random);
  for (Vtx_id g : neigs) {
    get_tuptok_cycle(start, g, t, k - 1, cycle_compact, edges, tuptok_cycles,
                     is_random);
  }
  cycle_compact.pop_back();
  edges.pop_back();
}

int CycleGraph::get_gray_degree(Vtx_id i) const {
  if (vertices[i].fix_gray != NO_EDGE) {
    return 1;
  } else {
    return vertices[i].grays.size();
  }
}

int CycleGraph::get_black_degree(Vtx_id i) const {
  return (vertices[i].black == NO_EDGE) ? 0 : 1;
}

int CycleGraph::get_red_degree(Vtx_id i) const {
  return (vertices[i].red == NO_EDGE) ? 0 : 1;
}

int CycleGraph::dcj_ir_distance(bool use_indel) const {
  int num_bal_cycles = this->balanced_cycles;
  int merges = 0;
  int splits = 0;

  if (!use_indel) {
    vector<int> unbalanced_weights;
    for (auto c : cycles) {
      if (get<1>(c) != 0) {
        unbalanced_weights.push_back(get<1>(c));
      }
    }
    int num_unbal_cycles = unbalanced_weights.size();

    // Merge possible pairs of unbalanced cycles
    for (size_t i = 0; i < unbalanced_weights.size(); i++) {
      for (size_t j = i + 1; j < unbalanced_weights.size(); j++) {
        if (unbalanced_weights[i] != 0 && unbalanced_weights[j] != 0 &&
            unbalanced_weights[i] + unbalanced_weights[j] == 0) {
          unbalanced_weights[i] = 0;
          unbalanced_weights[j] = 0;
          merges += 1;
          num_bal_cycles += 1;
          num_unbal_cycles -= 2;
        }
      }
    }

    // 1/3-approximation to merge possible triples of unbalanced cycles
    for (int i = 0; i < unbalanced_weights.size(); i++) {
      for (int j = 0; j < unbalanced_weights.size(); j++) {
        if (j == i)
          continue;
        for (int k = j + 1; k < unbalanced_weights.size(); k++) {
          if (k == i)
            continue;
          if (unbalanced_weights[i] != 0 && unbalanced_weights[j] != 0 &&
              unbalanced_weights[k] != 0 &&
              -unbalanced_weights[i] ==
                  unbalanced_weights[j] + unbalanced_weights[k]) {
            unbalanced_weights[i] = 0;
            unbalanced_weights[j] = 0;
            unbalanced_weights[k] = 0;
            merges += 2;
            num_bal_cycles += 1;
            num_unbal_cycles -= 3;
          }
        }
      }
    }

    // All remaining unbalanced cycles are merged into one
    merges += num_unbal_cycles - 1;
  }

  splits = (last_origin_vertex / 2) - num_bal_cycles;
  return merges + splits;
}
