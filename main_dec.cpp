#include <getopt.h>

#include <experimental/filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

#include "cycle/cycles.hpp"
#include "misc/io.hpp"
#include "misc/timer.hpp"
namespace fs = experimental::filesystem;
using namespace std;

#define N_POS_ARGS 1

struct Args {
  CommonArgs common_args; // common arguments for all main programs
  string heur;            // metaheuristic to generate multiple decompositions
  string dec_algo;        // algorithm to decompose the cycle graph
  bool all = false; // whether to output all decompositions or only the best one
  // Parameters for the genetic algorithm
  int tournament_size = 2;
  int mutation_rate = 50;
  int crossover_rate = 50;
};

void help(char *name) {
  cout << "usage: Find an alternating clean balanced cycle decomposition"
          "for the Weighted Labeled Breakpoint Graph. Also reports the DCJ and "
          "Interginic Indel distance for the resulting decomposition."
       << endl
       << "\t" << name << " DEC_ALGO [OPTIONS]" << endl
       << endl
       << "positional arguments:" << endl
       << "\tDEC_ALGO                the decomposition algorithm to use "
          "(1c2c3c for the heuristic and map for random atribution of signs).  "
          "So far 1c2c3c is only for unichromossomal genomes "
          "with a single copy of each gene."
       << endl
       << endl;
  common_help();
  cout << "\t-a, --all               print all cycles" << endl << endl << endl;

  exit(EXIT_SUCCESS);
}

void get_args(Args &args, int argc, char *argv[]) {
  extern char *optarg;
  extern int optind;
  int n_pos_args = 0;

  struct option longopts[] = {
      common_longopts[0], common_longopts[1], common_longopts[2],
      common_longopts[3], common_longopts[4], common_longopts[5],
      common_longopts[6], common_longopts[7], {"all", 0, NULL, 'a'},
  };

  char op;
  while ((op = getopt_long(argc, argv, (common_str + "a").c_str(), longopts,
                           NULL)) != -1) {
    switch (op) {
    case 'a':
      args.all = true;
      break;
    default:
      if (!read_common_args(args.common_args, op, optarg)) {
        if (op != 'h') {
          cout << "Unknown option: " << op << endl;
        }
        help(argv[0]);
      }
    }
  }
  for (int i = optind; i < argc; i++) {
    if (i == optind)
      args.dec_algo = argv[i];
    n_pos_args++;
  }

  if (n_pos_args != N_POS_ARGS) {
    cout << "Wrong number of positional arguments: " << n_pos_args << endl;
    help(argv[0]);
  }
}

CycleGraph *get_best_cg(CycleGraph *cg1, CycleGraph *cg2) {
  if (cg1->gain() > cg2->gain()) {
    delete cg2;
    return cg1;
  } else {
    delete cg1;
    return cg2;
  }
}

int main(int argc, char *argv[]) {
  Args args;
  ifstream is;
  unique_ptr<vector<string>> input_lines;

  get_args(args, argc, argv);

  // set generator
  random_device rd;
  mt19937 rand_gen(rd());

  if (args.common_args.input_file != "") {
    is.open(args.common_args.input_file);
    input_lines.reset(read_lines(is));
    is.close();
  } else {
    input_lines.reset(read_lines(cin));
  }

  // div controls how to read lines, either an instance is 2 lines (if
  // fill_zero) or an instance is 4 lines.
  int div = (args.common_args.fill_zero) ? 2 : 4;
  try {
    if (input_lines->size() % div == 1) {
      throw invalid_argument(
          "Number of lines is not multiple of 4 (or 2 if fill_zero).");
    }

    /* #pragma omp parallel for // Process each instance in parallel */
    for (size_t i = 0; i < input_lines->size(); i += div) {
      Timer timer;
      ofstream os;
      unique_ptr<CycleGraph> cg, cg_aux, cg_best;
      int name_idx = i / div;

      MultiGenomePair data;
      if (args.common_args.fill_zero) {
        data = input_mg((*input_lines)[i], (*input_lines)[i + 1],
                        args.common_args.extend);
      } else {
        data = input_mg((*input_lines)[i], (*input_lines)[i + 1],
                        (*input_lines)[i + 2], (*input_lines)[i + 3],
                        args.common_args.extend);
      }

      cg = make_unique<CycleGraph>(*data.g, *data.h, rand_gen,
                                   args.common_args.unsign);

      if (args.common_args.output_folder != "" && args.all) {
        os.open((args.common_args.output_folder /
                 fs::path(args.common_args.input_file).filename())
                    .string() +
                string(5 - to_string(name_idx).size(), '0') +
                to_string(name_idx) + "-all");
      }

      /* parallel */
      CycleGraph *cg_rand = new CycleGraph(*cg);
      cg_rand->decompose(false, args.dec_algo);

#pragma omp declare reduction(select_cg : CycleGraph * : omp_out =             \
                                  get_best_cg(omp_in, omp_out))
#pragma omp parallel for reduction(                                            \
        select_cg : cg_rand) // Process each decomposition in parallel
      for (int i = 1; i < args.common_args.iterations; ++i) {
        cg_rand = new CycleGraph(*cg);
        cg_rand->decompose(true, args.dec_algo);
      }
      cg_best.reset(new CycleGraph(*cg_rand));
      delete cg_rand;

      if (args.common_args.output_folder != "") {
        os.close();
        os.open((args.common_args.output_folder /
                 fs::path(args.common_args.input_file).filename())
                    .string() +
                string(5 - to_string(name_idx).size(), '0') +
                to_string(name_idx) + "-best");
      }

      output((args.common_args.output_folder != "") ? os : cout, *cg_best,
             timer.elapsed_time());
      timer.mark_time();

      // Add output for dcj distance
      if (args.common_args.output_folder != "") {
        os.close();
        os.open((args.common_args.output_folder /
                 fs::path(args.common_args.input_file).filename())
                    .string() +
                string(5 - to_string(name_idx).size(), '0') +
                to_string(name_idx) + "-dcj");
      }
      output((args.common_args.output_folder != "") ? os : cout,
             cg_best->dcj_ir_distance(args.common_args.unbalanced),
             timer.since_last_mark());
    }

  } catch (const invalid_argument &e) {
    cerr << "Something went wrong!!!" << endl;
    cerr << e.what() << endl;
  }

  return 0;
}
