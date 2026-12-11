#ifndef DATA_FRAME_HEADER
#define DATA_FRAME_HEADER

SEXP minimal_data_frame(SEXP obj, int nrows);
int dataframe_nrows(SEXP df);
SEXP dataframe_complete_nodes(SEXP data);
SEXP dataframe_latent_nodes(SEXP data);
SEXP c_dataframe_column(SEXP dataframe, SEXP name, bool drop, bool keep_names);
SEXP c_dataframe_column_set(SEXP dataframe, SEXP a, SEXP b, SEXP c);
SEXP fitnode2df(SEXP fitted, SEXP node, int n);
SEXP fit2df(SEXP fitted, int n);

#endif
