#include "pDCorTest.h"
#include <algorithm>
#include <vector>

// ---------------------------------------------------------------------------
  // Internal helpers (not exported to R)
// ---------------------------------------------------------------------------
  
  // Recode a vector of category labels to integer codes 0..L-1 (sorted order of
                                                                 // the distinct values). Returns the codes and sets n_levels = L.
                                                                 static arma::uvec recode_levels(const arma::vec &x, arma::uword &n_levels)
                                                                 {
                                                                   if (!x.is_finite())
                                                                     Rcpp::stop("Missing or non-finite values are not supported.");
                                                                   
                                                                   arma::vec u = arma::unique(x); // sorted
                                                                   n_levels = u.n_elem;
                                                                   
                                                                   arma::uvec codes(x.n_elem);
                                                                   for (arma::uword i = 0; i < x.n_elem; i++)
                                                                   {
                                                                     codes(i) = std::lower_bound(u.begin(), u.end(), x(i)) - u.begin();
                                                                   }
                                                                   return codes;
                                                                 }
                                                                 
                                                                 // G2 and df for ONE stratum.
                                                                 //  a, b      : global integer codes (0..ra-1, 0..rb-1) for all rows
                                                                 //  idx       : the rows belonging to this stratum
                                                                 //  ra, rb    : GLOBAL numbers of levels of A and B, so the table is aligned
                                                                 //              across strata (row m always means the same level of A)
                                                                 //  df        : (r_s - 1)(c_s - 1), with r_s / c_s the number of NON-EMPTY rows
                                                                 //              and columns in this stratum's table
static void g2_stratum(const arma::uvec &a, const arma::uvec &b,
                       const std::vector<arma::uword> &idx,
                       arma::uword ra, arma::uword rb,
                       double &G2, int &df)
{
  // Single pass tabulation
  arma::mat O(ra, rb, arma::fill::zeros);
  for (size_t t = 0; t < idx.size(); t++)
  {
    O(a(idx[t]), b(idx[t])) += 1.0;
  }

  arma::colvec rowz = arma::sum(O, 1);
  arma::rowvec colz = arma::sum(O, 0);
  double total = arma::accu(O);

  // Effective table dimensions (non-empty margins only)
  int r_s = 0, c_s = 0;
  for (arma::uword m = 0; m < ra; m++) if (rowz(m) > 0) r_s++;
  for (arma::uword n = 0; n < rb; n++) if (colz(n) > 0) c_s++;

  G2 = 0.0;
  if (total > 0)
  {
    for (arma::uword m = 0; m < ra; m++)
    {
      if (rowz(m) == 0) continue;
      for (arma::uword n = 0; n < rb; n++)
      {
        if (O(m, n) > 0)
        {
          double E = rowz(m) * colz(n) / total; // > 0 whenever O(m,n) > 0
          G2 += O(m, n) * std::log(O(m, n) / E);
        }
      }
    }
    G2 *= 2.0;
    if (G2 < 0) G2 = 0; // guard against tiny negative rounding error
  }

  df = (r_s > 0 && c_s > 0) ? (r_s - 1) * (c_s - 1) : 0;
}

// ---------------------------------------------------------------------------
// Exported functions
// ---------------------------------------------------------------------------

// Maps each row of sep_vectors to a dense stratum id 0..(#observed strata - 1).
// Distinct rows always get distinct ids (no collisions, no limit of 10 levels,
// no overflow): variables are folded in one at a time and re-ranked after each.
// [[Rcpp::export]]
arma::vec matrix_to_string(arma::mat sep_vectors)
{
  arma::uword n = sep_vectors.n_rows;
  arma::uword p = sep_vectors.n_cols;

  arma::uvec ids(n, arma::fill::zeros);

  for (arma::uword j = 0; j < p; j++)
  {
    arma::uword L;
    arma::uvec codes = recode_levels(sep_vectors.col(j), L);

    // ids < (#strata so far) <= n and codes < L <= n, so this fits easily
    arma::uvec combined = ids * L + codes;

    arma::uvec u = arma::unique(combined);
    for (arma::uword i = 0; i < n; i++)
    {
      ids(i) = std::lower_bound(u.begin(), u.end(), combined(i)) - u.begin();
    }
  }
  return arma::conv_to<arma::vec>::from(ids);
}

// G2 and df for a single (unstratified) A x B table.
// NOTE: signature changed from the original (no tot_*_size args, returns a List).
// [[Rcpp::export]]
List get_G2_one(arma::vec A, arma::vec B)
{
  if (A.n_elem != B.n_elem) Rcpp::stop("A and B must have the same length.");

  arma::uword ra, rb;
  arma::uvec a = recode_levels(A, ra);
  arma::uvec b = recode_levels(B, rb);

  std::vector<arma::uword> idx(A.n_elem);
  for (arma::uword i = 0; i < A.n_elem; i++) idx[i] = i;

  double G2;
  int df;
  g2_stratum(a, b, idx, ra, rb, G2, df);

  return List::create(_["statistic"] = G2, _["dof"] = df);
}

// Sums G2 and df over the OBSERVED strata of S.
// NOTE: signature/return changed from the original (returns a List).
// [[Rcpp::export]]
List get_G2_all(arma::vec A, arma::vec B, arma::vec S)
{
  if (A.n_elem != B.n_elem || A.n_elem != S.n_elem)
    Rcpp::stop("A, B and S must have the same length.");

  arma::uword ra, rb, rs;
  arma::uvec a = recode_levels(A, ra);
  arma::uvec b = recode_levels(B, rb);
  arma::uvec s = recode_levels(S, rs);

  // Group row indices by stratum (O(n), no repeated reallocation)
  std::vector<std::vector<arma::uword> > members(rs);
  for (arma::uword i = 0; i < s.n_elem; i++)
  {
    members[s(i)].push_back(i);
  }

  double G_stat = 0.0;
  int dof = 0;

  for (arma::uword st = 0; st < rs; st++)
  {
    double G2;
    int df_s;
    g2_stratum(a, b, members[st], ra, rb, G2, df_s);
    G_stat += G2;
    dof += df_s;
  }

  return List::create(_["statistic"] = G_stat, _["dof"] = dof);
}

// [[Rcpp::export]]
List condInttestdis(arma::mat df, const size_t &i, const size_t &j,
                    const arma::uvec &k, const double &signif_level)
{
  size_t k_size = k.size();

  arma::vec A = df.col(i);
  arma::vec B = df.col(j);
  arma::mat S_m(df.n_rows, k_size);

  // Use c (not j) as loop index so the column parameter j is not shadowed
  for (size_t c = 0; c < k_size; c++)
  {
    S_m.col(c) = df.col(k(c));
  }

  // Dense stratum ids (all rows share id 0 if the conditioning set is empty)
  arma::vec S = matrix_to_string(S_m);

  List res = get_G2_all(A, B, S);
  double statistic = res["statistic"];
  int dof = res["dof"];

  double pval;
  bool accept_H0;

  if (dof <= 0)
  {
    // Nothing testable (e.g. constant variable, or no stratum with >= 2 levels
    // of both A and B): no evidence against independence.
    pval = 1.0;
    accept_H0 = true;
  }
  else
  {
    // Upper tail computed directly: avoids 1 - pchisq cancellation
    pval = R::pchisq(statistic, dof, false, false);
    accept_H0 = (pval >= signif_level); // equivalent to statistic <= qchisq(1 - alpha, dof)
  }

  return List::create(
    _["result"] = accept_H0,
    _["statistic"] = statistic,
    _["pval"] = pval,
    _["dof"] = dof
  );
}