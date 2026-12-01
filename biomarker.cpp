#include <Rcpp.h>
using namespace Rcpp;

// Modular helper to build a row in the transition matrix using competing rates
void set_transition_row(NumericMatrix& m_P, int from_state, int fallback, double dt, int cycle) {

  //Pull original probabilities
  int n_states = m_P.ncol();
  std::vector<double> P(n_states);
  for(int h=0; h < n_states; ++h){
    P[h] = m_P(from_state,h);
  }

  //Potential next states
  std::vector<int> to_states;
  for (int j = 0; j < n_states; ++j){
    if(P[j] != 0){
      to_states.push_back(j);
    }
  }

  // Build new row
  std::vector<double> new_row(n_states, 0.0);

  //Set p_die
  new_row[n_states-1] = P[n_states-1];

  //Remaining on Priority
  for (int i = to_states.size() - 1; i >= 0; --i) {
    int to = to_states[i];
    if(to == n_states-1) continue;
    double row_sum = std::accumulate(new_row.begin(), new_row.end(), 0.0);
    double remaining_prob = 1-row_sum;
    if(P[to] > remaining_prob){
      new_row[to] = std::max(remaining_prob, 0.0);
    }else{
      new_row[to] = P[to];
    }
  }

  //Add remaining
  double row_sum = std::accumulate(new_row.begin(), new_row.end(), 0.0);
  new_row[fallback] =  std::max(0.0, 1-row_sum);

  for (int j = 0; j < n_states; ++j) {
    m_P(from_state, j) = new_row[j];
  }

}

#include <unordered_map>

// Create a state map to make transitions easier to calculate
class StateMap {
public:
  explicit StateMap(CharacterVector names) : names_(names) {
    for (int i = 0; i < names.size(); ++i) idx_[as<std::string>(names[i])] = i;
  }
  int operator()(const std::string& nm) const {
    auto it = idx_.find(nm);
    if (it == idx_.end()) stop("Unknown state name: '" + nm + "'");
    return it->second;
  }
  int size() const { return names_.size(); }
  CharacterVector names() const { return names_; }
private:
  CharacterVector names_;
  std::unordered_map<std::string, int> idx_;
};

//Build Transition Matrices
List generate_transition_matrices(int n_cycles, NumericVector p_die_vec, NumericVector v_dd, List params) {

  double trtment = as<double>(params["trtment"]);

  // ---- States (order is set in R; C++ only uses names) ----
  CharacterVector state_names = params["statenames"];
  StateMap S(state_names);
  int n_states = S.size();

  const int TREAT         = S("treat");
  const int NOPROG_NOCT   = S("no_prog");
  const int PROG_TRT1     = S("prog_trt1");
  const int PROG_TRT2     = S("prog_trt2");
  const int PROG_TRT3     = S("prog_trt3");
  const int PROG_TRT4     = S("prog_trt4");
  const int PROG_TRT5     = S("prog_trt5");
  const int PROG_TRT6     = S("prog_trt6");
  const int PROG_TRT7     = S("prog_trt7");
  const int PROG_TRT8     = S("prog_trt8");
  const int PROG_NOCT     = S("prog");
  const int NOPROG_CT     = S("no_prog_ctox");
  const int PROG_CT       = S("prog_ctox");
  const int DDEATH        = S("disease_die");
  const int DEATH         = S("ac_death");

  // Absorbing states listed explicitly; everything else is "alive"
  std::vector<int> absorbing = {DDEATH, DEATH};
  std::vector<int> alive; //All states not in absorbing
  for (int s = 0; s < n_states; ++s)
    if (std::find(absorbing.begin(), absorbing.end(), s) == absorbing.end()) alive.push_back(s);

  // ---- Probabilities ----
  NumericVector p_prog_vec = params["p_prog"];
  double p_discontinue = as<double>(params["p_discontinue"]);
  int    prog_cutoff   = as<int>(params["prog_cutoff_cycle"]);
  double p_prog_cutoff = as<double>(params["p_prog_cutoff"]);
  // Cycle at which treatment ends (default 3 = 1 year); the calculator sets it for new strategies
  int trt_end = params.containsElementNamed("trt_end_cycle") ? as<int>(params["trt_end_cycle"]) : 3;
  double p_ct = 0.0, p_noct = 1.0, p_prog = 0.0;

  if (trtment) {
    p_ct   = as<double>(params["p_cTox"]);
    p_noct = 1.0 - p_ct;
  }

  // Untreated arms progress into the prog_trt tunnel; treated arms go straight to prog
  const int PROG_ENTRY = trtment ? PROG_NOCT : PROG_TRT1;

  // Fallback per state: default = stay
  std::vector<int> fallback(n_states);
  for (int s = 0; s < n_states; ++s) fallback[s] = s;

  // Tunnel STATES
  const std::vector<int> tunnel = {PROG_TRT1, PROG_TRT2, PROG_TRT3, PROG_TRT4,
                                   PROG_TRT5, PROG_TRT6, PROG_TRT7, PROG_TRT8};
  for (size_t k = 0; k + 1 < tunnel.size(); ++k) fallback[tunnel[k]] = tunnel[k + 1];
  fallback[PROG_TRT8] = PROG_NOCT;

  List trans_matrices(n_cycles);


  for (int cycle = 0; cycle < n_cycles; ++cycle) {

    // After the cutoff, every strategy uses p_prog_cutoff
    if (cycle >= prog_cutoff) p_prog = p_prog_cutoff;
    else p_prog = (p_prog_vec.size() == 1) ? p_prog_vec[0] : p_prog_vec[cycle];

    // Set transition matrix structure
    NumericMatrix P(n_states, n_states);
    double p_die = (cycle < p_die_vec.size()) ? p_die_vec[cycle] : 1.0;

    //Set p_die
    if (p_die >= 1.0) {
      for (int s : alive) {
        for (int j = 0; j < n_states; ++j) P(s, j) = 0.0;
        P(s, DEATH) = 1.0;
      }
    } else {

      // All-cause death from every alive state
      for (int s : alive) P(s, DEATH) = p_die;

      // From Treat
      P(TREAT, NOPROG_NOCT) = p_discontinue * p_noct * (1 - p_prog);
      P(TREAT, NOPROG_CT)   = p_discontinue * p_ct   * (1 - p_prog);
      P(TREAT, PROG_NOCT)   = p_noct * p_prog;
      P(TREAT, PROG_CT)     = p_ct   * p_prog;

      // At trt_end (default cycle 3): treatment ends
      if (cycle == trt_end) {
        P(TREAT, NOPROG_NOCT) = (1.0 - p_prog) * p_noct;
        P(TREAT, NOPROG_CT)   = (1.0 - p_prog) * p_ct;
        P(TREAT, PROG_NOCT)   = p_prog * p_noct;
        P(TREAT, PROG_CT)     = p_prog * p_ct;
      }

      // No progression -> progression
      P(NOPROG_NOCT, PROG_ENTRY) = p_prog;
      P(NOPROG_CT,   PROG_CT)   = p_prog;

      // Progression -> disease death (incl. tunnel states)
      P(PROG_NOCT, DDEATH) = v_dd[cycle];
      P(PROG_CT,   DDEATH) = v_dd[cycle];
      for (int s : tunnel) {
        P(s, DDEATH) = v_dd[cycle];
        if (s != PROG_TRT8) P(s, PROG_NOCT) = p_discontinue;
      }

      // Remainder goes to fallback: self for most states, next tunnel state for prog_trt
      for (int s : alive) set_transition_row(P, s, fallback[s], 0.25, cycle);
    }

    for (int s : absorbing) P(s, s) = 1.0;

    // Named rows/cols so matrices are readable when inspected in R
    P.attr("dimnames") = List::create(state_names, state_names);
    trans_matrices[cycle] = P;
  }

  return trans_matrices;
}

// [[Rcpp::export]]
List markov(List params, DataFrame lt_Mort) { // , std::string variable) {

  double discount_rate = params["dis_rate"];
  double trtment = as<double>(params["trtment"]);
  double test = as<double>(params["test"]);

  // Extract columns from Mortality table
  IntegerVector age_col = lt_Mort["index"];
  NumericVector prob_col = lt_Mort["p_die"];

  // Vector of Disease Death
  NumericVector v_dd = params["v_dd"];

  NumericVector init_state = params["init_state"];
  NumericVector state_costs = params["state_costs"];
  NumericVector state_utilities = params["state_utilities"];
  int n_cycles = params["cycles"];

  List matrices = generate_transition_matrices(n_cycles, prob_col, v_dd, params);

  int n_states = params["n_healthstates"];
  NumericMatrix trace(n_cycles + 1, n_states);
  trace(0, _) = init_state;


  //Costs and Utility per cycle
  NumericVector cost_by_cycle(n_cycles+1);
  NumericVector utility_by_cycle(n_cycles+1);


  NumericVector current_state = clone(init_state);

  //Initial State Costs & Utilities
  double total_cost = 0.0;
  for (int i = 0; i < n_states; ++i) {total_cost += current_state[i] * state_costs[i];}
  total_cost *= 0.5;   // half-cycle correction at cycle 0 (state costs only)

  double p_AT_M = as<double>(params["p_aTox_minor"]);
  double p_AT_S = as<double>(params["p_aTox_major"]);
  double c_AT_M = as<double>(params["c_aTox_minor"]);
  double c_AT_S = as<double>(params["c_aTox_major"]);
  total_cost += p_AT_M*c_AT_M + p_AT_S*c_AT_S;

  if(test){
    double c_test = as<double>(params["c_test"]);
    total_cost += c_test;
    }

  double total_utility = 0.0;
  for (int i = 0; i < n_states; ++i) {total_utility += current_state[i] * state_utilities[i];}

  double u_AT_M = as<double>(params["u_aTox_minor"]);
  double u_AT_S = as<double>(params["u_aTox_major"]);

  total_utility =  1 * (1-p_AT_M-p_AT_S) + u_AT_M * p_AT_M + u_AT_S * p_AT_S;

  total_utility = total_utility/4;
  total_utility *= 0.5;   // half-cycle correction at cycle 0

  cost_by_cycle[0] = total_cost;
  utility_by_cycle[0] = total_utility;

  for (int t = 1; t <= n_cycles; ++t) {
    // Multiply state distribution by transition matrix
    NumericMatrix trans_matrix = matrices[t - 1];
    NumericVector next_state(n_states);

    for (int i = 0; i < n_states; ++i) {
      double temp = 0.0;
      for (int j = 0; j < n_states; ++j) {
        temp += current_state[j] * trans_matrix(j, i);
      }
      next_state[i] = temp;
    }

    current_state = next_state;
    trace(t, _) = current_state;


    // Accumulate discounted costs and utilities
    double disc = pow(1.0 / (1.0 + discount_rate), t);

    //Sum costs
    double costs_this_cycle = 0;
    for (int i = 0; i < n_states; ++i) {
      costs_this_cycle += current_state[i] * state_costs[i];
    }

    //Half cycle correction
    if(t==n_cycles){
      costs_this_cycle *= 0.5;
    }

    total_cost += costs_this_cycle * disc;
    cost_by_cycle[t] = costs_this_cycle * disc;

    //Sum Utility
    double utility_this_cycle = 0;
    for (int i = 0; i < n_states; ++i) {
      utility_this_cycle += current_state[i] * state_utilities[i];
    }

    //Half cycle correction
    if(t==0 || t==n_cycles){
      utility_this_cycle *= 0.5;
    }

    //Divide to match cycle length
    utility_this_cycle =  utility_this_cycle/4;

    //Total Utility
    total_utility += utility_this_cycle * disc;
    utility_by_cycle[t] = utility_this_cycle* disc;
  }

  // Create cycle index for the trace
  IntegerVector cycle = seq(0, n_cycles);

  // Build a DataFrame from the trace matrix
  DataFrame df;

  for (int j = 0; j < n_states; ++j) {
    df.push_back(trace(_, j), "State" + std::to_string(j));
  }

  df.push_front(cycle, "cycle");

  return List::create(
    Named("trace") = df,
    Named("matrices") = matrices,
    Named("total_cost") = total_cost,
    Named("total_utility") = total_utility,
    Named("cost_by_cycle") = cost_by_cycle,
    Named("utility_by_cycle") = utility_by_cycle
  );
}
