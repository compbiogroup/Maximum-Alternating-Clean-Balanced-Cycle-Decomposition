#include "io.hpp"
#include "genome.hpp"
#include "permutation.hpp"
#include "../cycle/cycles.hpp"
#include <iostream>
#include <sstream>

bool read_common_args(CommonArgs &args, char op, char *optarg) {
  switch (op) {
  case 'i':
    args.input_file = optarg;
    break;
  case 'o':
    args.output_folder = optarg;
    break;
  case 'k':
    args.iterations = atoi(optarg);
    break;
  case 'e':
    args.extend = true;
    break;
  case 'z':
    args.fill_zero = true;
    break;
  case 'u':
    args.unsign = true;
    break;
  case 'd':
    args.unbalanced = true;
    break;
  default:
    return false; // Unknown option
  }
  return true;
}

void common_help() {
  cout
      << "optional arguments:" << endl
      << "\t-h, --help              show this help message and exit" << endl
      << "\t-i, --input INPUT       "
      << "input file (if not provided stdin is "
         "used). Each 4 lines of the input file correspond to a instance, "
         "each line has a list of space separated values, and represent in "
         "order the origin strings, the origin intergenic regions lists, the "
         "target strings, and the target intergenic regions lists. Mutliple "
         "chromossomes must be separeted by the charactere ; both in the "
         "strings "
         "and intergenic regions lists. An linear chromossome may be proceeded "
         "by "
         "the charactere L and an circular chromossome must be proceeded by an "
         "charactere C (if there is no letter it is assumed linear). The"
         "intergenic region between the first and last gene of a "
         "circular chromossome must be the last on the list. If the -z"
         "option is used, each 2 lines correspond to a instance. There is two"
         "options to represent genes to be inserted or deleted, either with the"
         "number zero or with a number that appear in only one of the genomes."
      << endl
      << "\t-o, --output OUTPUT     output folder (if not provided stdout is "
         "used)"
      << endl
      << "\t-k, --iterations ITER   number of iterations (default 100)" << endl
      << endl
      << "\t-e, --extend            whether to extend (cap) the genomes before "
         "apply the algorithm. Should always be used with multiple "
         "chromossomes and is ignore in circular chromossomes. In "
         "unichromossomal linear genomes the genomes may "
         "already be extended."
      << endl
      << "\t-z, --zero              fill intergenic regions with zero instead "
         "of reading them."
      << endl
      << "\t-u, --unsign          use unsigned genomes (default is signed)."
      << "\t-d, --unbalanced      allows the genomes to have distinct sets of genes."
      << endl;
}

vector<string> *read_lines(istream &is) {
  auto input_lines = new vector<string>();

  for (string line; getline(is, line);) {
    if (line.at(0) != '#') {
      input_lines->push_back(line);
    }
  }

  return input_lines;
}

GenomePair input(string &line1, string &line2, bool extend) {
  string str;
  GenomePair data;

  data.g = make_unique<Genome>(line1, extend);
  data.h = make_unique<Genome>(line2, extend);
  mark_alphas(data);

  return data;
}

GenomePair input(string &line1, string &line2, string &line3, string &line4, bool extend) {
  string str;
  GenomePair data;

  data.g = make_unique<Genome>(line1, line2, extend);
  data.h = make_unique<Genome>(line3, line4, extend);
  mark_alphas(data);

  return data;
}

MultiGenomePair input_mg(string &line1, string &line2, bool extend) {
  string str;
  MultiGenomePair data;

  data.g = make_unique<MultiGenome>(line1, extend);
  data.h = make_unique<MultiGenome>(line2, extend);
  mark_alphas(data);

  return data;
}

MultiGenomePair input_mg(string &line1, string &line2, string &line3, string &line4, bool extend) {
  string str;
  MultiGenomePair data;

  data.g = make_unique<MultiGenome>(line1, line2, extend);
  data.h = make_unique<MultiGenome>(line3, line4, extend);
  mark_alphas(data);

  return data;
}

void output(ostream &os, int dist, double time) {
  os << "Dist: " << dist;
  os.precision(5);
  os << fixed;
  os << ", Wall Time: " << time << "s" << endl;
}

void output(ostream &os, string &dist_etc, double time) {
  os << dist_etc << endl;
}

void output(ostream &os, const Permutation &perm, bool indel_zero) {
  for (size_t i = 1; i <= perm.size(); i++) {
    if (indel_zero && perm.check_alpha(i)) {
      os << "0 ";
    } else {
      os << perm[i] << " ";
    }
  }
  os << endl;
  for (size_t i = 1; i <= perm.size() - 1; i++) {
    os << perm.get_ir(i) << " ";
  }
  os << endl;
  for (size_t i = 1; i <= perm.size() - 1; i++) {
    os << perm.get_ir_target(i) << " ";
  }
  os << endl;
}

void output(ostream &os, const CycleGraph &cyc_dec, double time) {
  os << "Dec: " << cyc_dec;
  os.precision(5);
  os << fixed;
  os << ", Wall Time: " << time << "s" << endl;
}

void output(ostream &os, GenomePair &data) {
    for (int i = 1; i <= int(data.g->size()); i++) {
            os << (*data.g)[i] << " ";
    }
    os << endl;
    for (int i = 1; i <= int(data.h->size()); i++) {
            os << (*data.h)[i] << " ";
    }
    os << endl;
}

void output(ostream &os, PermsIrs perms_irs) {
    for (size_t i = 0; i < perms_irs.s_n - 1; i++) {
        os << perms_irs.s[i] << " ";
    }
    os << perms_irs.s[perms_irs.s_n - 1] << endl;
    for (size_t i = 0; i < perms_irs.s_n - 2; i++) {
        os << perms_irs.s_ir[i] << " ";
    }
    os << perms_irs.s_ir[perms_irs.s_n - 2] << endl;
    for (size_t i = 0; i < perms_irs.p_n - 1; i++) {
        os << perms_irs.p[i] << " ";
    }
    os << perms_irs.p[perms_irs.p_n - 1] << endl;
    for (size_t i = 0; i < perms_irs.p_n - 2; i++) {
        os << perms_irs.p_ir[i] << " ";
    }
    os << perms_irs.p_ir[perms_irs.p_n - 2] << endl;
}

void output(ostream &os, CommonPartition cp) {
    for (auto b : cp.breaks_s) {
        os << b << " ";
    }
    os << endl;
    for (auto b : cp.breaks_p) {
        os << b << " ";
    }
    os << endl;
}
