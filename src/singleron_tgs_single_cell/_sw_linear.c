/* Exact linear-gap Smith–Waterman (match/mismatch/gap), full-query hits.
 * Same recurrence as tgs_barcode_stage1.sw_all_full_query_hits (Python).
 * Build: gcc -O3 -fPIC -shared -o _sw_linear.so _sw_linear.c
 */
#include <stdlib.h>
#include <string.h>

typedef struct {
  int score;
  int start;
  int end;
  int matches;
  int mismatches;
  int insertions;
  int deletions;
} SwHit;

static int traceback_hit(
  const char *query,
  const char *target,
  const int *h,
  const unsigned char *p,
  int m,
  int n,
  int end_j,
  SwHit *out
) {
  int i = m;
  int j = end_j;
  int mm = 0, ins = 0, dele = 0, matches = 0;
  int start_j = end_j;
  const int row = n + 1;

  while (i && j && h[i * row + j] > 0) {
    unsigned char move = p[i * row + j];
    if (move == 1) {
      if (query[i - 1] == target[j - 1])
        matches++;
      else
        mm++;
      i--;
      j--;
      start_j = j;
    } else if (move == 2) {
      dele++;
      i--;
    } else if (move == 3) {
      ins++;
      j--;
    } else {
      break;
    }
  }
  if (i != 0)
    return 0;
  out->score = h[m * row + end_j];
  out->start = start_j;
  out->end = end_j;
  out->matches = matches;
  out->mismatches = mm;
  out->insertions = ins;
  out->deletions = dele;
  return 1;
}

/* Returns number of unique (start,end) hits written to out (≤ max_out). */
int sw_all_full_query_hits_c(
  const char *query,
  int m,
  const char *target,
  int n,
  int match,
  int mismatch,
  int gap,
  SwHit *out,
  int max_out
) {
  int i, j;
  int row;
  int *h = NULL;
  unsigned char *p = NULL;
  int n_out = 0;

  if (!query || !target || m <= 0 || n <= 0 || !out || max_out <= 0)
    return 0;

  row = n + 1;
  h = (int *)calloc((size_t)(m + 1) * (size_t)row, sizeof(int));
  p = (unsigned char *)calloc((size_t)(m + 1) * (size_t)row, sizeof(unsigned char));
  if (!h || !p) {
    free(h);
    free(p);
    return 0;
  }

  for (i = 1; i <= m; i++) {
    char qbase = query[i - 1];
    int *h_i = h + i * row;
    int *h_im = h + (i - 1) * row;
    unsigned char *p_i = p + i * row;
    for (j = 1; j <= n; j++) {
      int diag = h_im[j - 1] + (qbase == target[j - 1] ? match : mismatch);
      int up = h_im[j] + gap;
      int left = h_i[j - 1] + gap;
      /* Match Python: best = max(0, diag, up, left); prefer diag, then up, then left. */
      int best = 0;
      unsigned char move = 0;
      if (diag >= up && diag >= left && diag > 0) {
        best = diag;
        move = 1;
      } else if (up >= left && up > 0) {
        best = up;
        move = 2;
      } else if (left > 0) {
        best = left;
        move = 3;
      }
      h_i[j] = best;
      p_i[j] = move;
    }
  }

  for (j = 1; j <= n; j++) {
    int score = h[m * row + j];
    SwHit hit;
    int k, found;
    if (score <= 0)
      continue;
    if (!traceback_hit(query, target, h, p, m, n, j, &hit))
      continue;
    found = 0;
    for (k = 0; k < n_out; k++) {
      if (out[k].start == hit.start && out[k].end == hit.end) {
        if (hit.score > out[k].score)
          out[k] = hit;
        found = 1;
        break;
      }
    }
    if (!found && n_out < max_out)
      out[n_out++] = hit;
  }

  free(h);
  free(p);
  return n_out;
}
