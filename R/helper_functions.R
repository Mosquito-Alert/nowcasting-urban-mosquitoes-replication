# helper_functions.R
#
# Small utilities used across the pipeline: messages from parallel workers, day counts,
# a distance-to-proximity transform, queen contiguity, the inverse hyperbolic sine, and
# predictions made in chunks of points.

## message_parallel ####
#' Send a message from within parallel (mclapply) loops
#' @param ... message components to print
#' @return None. Prints message to stdout.
message_parallel <- function(...){
  system(sprintf('echo "\n%s\n"', paste0(..., collapse="")))
}

## scaling helpers ####

## make_nday ####
#' Count days since start date
#' @param this_date Date
#' @param start_date Reference start date
#' @return Integer number of days
make_nday = function(this_date, start_date){
  as.integer(this_date - start_date)
}

## ddf ####
#' Convert distance to proximity using negative exponential function
#' @param d Distance
#' @param a Exponential rate (default 0.01)
#' @param b Exponent (default 1)
#' @return Proximity value
ddf = function(d, a=.01, b=1) exp(-a*(d^b))

## st_queen ####
#' Compute queen contiguity spatial relationships
#' @param a sf object
#' @param b sf object (default a)
#' @return Logical matrix of contiguity
st_queen <- function(a, b = a) st_relate(a, b, pattern = "F***T****", sparse=FALSE)


#' Inverse hyperbolic sine transformation
#' @param x Numeric vector
#' @return Transformed vector
ihs <- function(x) {
  y <- log(x + sqrt(x ^ 2 + 1))
  return(y)
}

# chunkified predictions ####
#' Make predictions in chunks of points to limit memory use
#' @param pred_points Data frame of prediction points
#' @param model Fitted model object
#' @param chunksize Size of each chunk (default 1000)
#' @param ndraws Number of draws for predictions (default 1000)
#' @param allow_new_levels Whether to allow new levels in factors (default TRUE)
#' @param re_formula Optional re_formula for predictions (default NULL)
#' @param message Whether to print progress messages (default FALSE)
#' @param pass.message Message to pass in progress updates (default NULL)
#' @param ncores Number of cores for parallel processing (default NA: the chunks are processed in sequence)
#' @param eta_draws Optional draws of the Mosquito Alert model's linear predictor (points x draws, rows
#'   aligned with pred_points), for predictions from the BG trap model
#' @param seed Seed for the posterior sample of the Mosquito Alert model (INLA)
#' @return Data table of predictions, one row per point and one column per draw
chunkified_predictions = function(pred_points, model, chunksize = 1000, ndraws = 1000, allow_new_levels = TRUE, re_formula = NULL, message = FALSE, pass.message = NULL, ncores = NA, eta_draws = NULL, seed = 1L){
  ## When the model is the Mosquito Alert model (INLA), its latent field is
  ## sampled once here and reused in every chunk, so that all points share the
  ## same posterior draws. The aggregation that combines draws across points
  ## (summarise_draws_by_group) is valid only then.
  inla_ma = exists("is_inla_ma_model") && is_inla_ma_model(model)
  .samp = if (inla_ma) inla_sample_seeded(model$fit, ndraws, seed = seed, verbose = FALSE) else NULL
  ## BG trap model: when the caller supplies the eta draws of the Mosquito Alert
  ## model, they are pushed through the BG trap model at the latent value instead
  ## of letting brms re-sample the me() covariate as independent noise per row
  ## (see bg_epred_latent_eta). Draw d of the BG trap model's posterior is paired
  ## with draw d of the Mosquito Alert model's posterior in every chunk.
  epred1 = function(nd, rows = NULL){
    if (inla_ma) return(inla_ma_epred(model, nd, ndraws = ndraws, .samples = .samp))
    if (!is.null(eta_draws)) {
      ed  <- t(as.matrix(eta_draws)[rows, , drop = FALSE])       # draws x points
      ids <- .bg_aligned_draw_ids(model, nrow(ed))
      return(bg_epred_latent_eta(model, nd, eta_draws = ed[seq_along(ids), , drop = FALSE],
                                 draw_ids = ids, re_formula = re_formula,
                                 allow_new_levels = allow_new_levels, prepared = TRUE))
    }
    if (!is.null(attr(model, "bg_ma_model_scalers", exact = TRUE)))   # a BG count fit: clamp + pinned eta
      return(bg_epred_latent_eta(model, nd, ndraws = ndraws, re_formula = re_formula,
                                 allow_new_levels = allow_new_levels))
    posterior_epred(model, newdata = nd, allow_new_levels = allow_new_levels, ndraws = ndraws, re_formula = re_formula)
  }
  if(is.na(ncores)){
    rbindlist(lapply(seq(1, nrow(pred_points), chunksize), function(i){
      if(message){
        n_points = nrow(pred_points)
        message_parallel(paste0(pass.message, " ", i, "/", n_points))
      }
      as.data.table(t(epred1(pred_points[i:min(nrow(pred_points), (i+(chunksize-1)))], rows = i:min(nrow(pred_points), (i+(chunksize-1))))))
    }))} else{
      
      # setting up to chop pred_points into a list of chunks
      n = nrow(pred_points)
      x = seq(1, nrow(pred_points), chunksize)
      pred_points[, split_cat:=unlist(lapply(x, function(i){
        nreps = length(i:min(n, (i+(chunksize-1))))
        rep(i, nreps)
      }))]
      
      # chopping them
      pred_points_chunked = split(pred_points, by = 'split_cat')
      
      # now passing the chunks into mclapply
      rbindlist(mclapply(pred_points_chunked, function(this_pred_points_chunk){
        if(message){
          i = as.character(this_pred_points_chunk[1,"split_cat"])
          message_parallel(paste0(pass.message, " ", i, "/", n))
        }
        .i0 <- as.integer(this_pred_points_chunk$split_cat[1])
        as.data.table(t(epred1(this_pred_points_chunk, rows = .i0:(.i0 + nrow(this_pred_points_chunk) - 1L))))
      }, mc.cores = ncores))}
}

