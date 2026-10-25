# Temporal-convolution DDPM implemented entirely through the native R torch API.
# The diffusion objective and reverse kernel follow Ho, Jain and Abbeel (2020).
# The cosine variance schedule follows Nichol and Dhariwal (2021).
# This compact convolutional architecture is not the Diffusion-TS architecture.

ddpm_schedule <- function(steps, offset = 0.008, maximum_beta = 0.999) {
  u <- (0:steps) / steps
  cumulative <- cos((u + offset) / (1 + offset) * pi / 2)^2
  cumulative <- cumulative / cumulative[1L]
  beta <- pmin(1 - cumulative[-1L] / cumulative[-length(cumulative)], maximum_beta)
  alpha <- 1 - beta
  alpha_bar <- cumprod(alpha)
  previous <- c(1, head(alpha_bar, -1L))
  list(
    beta = beta, alpha = alpha, alpha_bar = alpha_bar,
    previous_alpha_bar = previous,
    posterior_variance = beta * (1 - previous) / (1 - alpha_bar),
    clean_coefficient = sqrt(previous) * beta / (1 - alpha_bar),
    noisy_coefficient = sqrt(alpha) * (1 - previous) / (1 - alpha_bar)
  )
}

ddpm_time_features <- function(steps, dimension = 32L) {
  stopifnot(dimension %% 2L == 0L)
  frequencies <- exp(-log(10000) * (0:(dimension / 2L - 1L)) /
                       (dimension / 2L - 1L))
  phase <- outer(as.numeric(steps), frequencies)
  cbind(sin(phase), cos(phase))
}

ddpm_residual_block <- torch::nn_module(
  "DDPMResidualBlock",
  initialize = function(channels, time_dimension, dilation) {
    self$normalization1 <- torch::nn_group_norm(8L, channels)
    self$convolution1 <- torch::nn_conv1d(
      channels, channels, kernel_size = 3L,
      padding = dilation, dilation = dilation
    )
    self$time_projection <- torch::nn_linear(time_dimension, channels)
    self$normalization2 <- torch::nn_group_norm(8L, channels)
    self$convolution2 <- torch::nn_conv1d(
      channels, channels, kernel_size = 3L,
      padding = dilation, dilation = dilation
    )
  },
  forward = function(x, time_embedding) {
    hidden <- self$convolution1(torch::nnf_silu(self$normalization1(x)))
    hidden <- hidden + self$time_projection(time_embedding)$unsqueeze(3L)
    hidden <- self$convolution2(torch::nnf_silu(self$normalization2(hidden)))
    (x + hidden) / sqrt(2)
  }
)

ddpm_network <- torch::nn_module(
  "TemporalConvolutionDDPM",
  initialize = function(dimension, channels, time_dimension, dilations) {
    self$input <- torch::nn_conv1d(dimension, channels, kernel_size = 1L)
    self$time1 <- torch::nn_linear(time_dimension, 2L * time_dimension)
    self$time2 <- torch::nn_linear(2L * time_dimension, 2L * time_dimension)
    self$blocks <- torch::nn_module_list(lapply(as.integer(dilations), function(d) {
      ddpm_residual_block(channels, 2L * time_dimension, d)
    }))
    self$output_normalization <- torch::nn_group_norm(8L, channels)
    self$output <- torch::nn_conv1d(channels, dimension, kernel_size = 1L)
  },
  forward = function(x, time_features) {
    time_embedding <- self$time2(torch::nnf_silu(self$time1(time_features)))
    hidden <- self$input(x)
    for (i in seq_along(self$blocks)) {
      hidden <- self$blocks[[i]](hidden, time_embedding)
    }
    self$output(torch::nnf_silu(self$output_normalization(hidden)))
  }
)

ddpm_make_network <- function(config) {
  ddpm_network(
    length(config$series), as.integer(config$channels),
    as.integer(config$time_embedding_dimension), as.integer(config$dilations)
  )
}

ddpm_window_tensor <- function(values, starts, length, device = "cpu") {
  # Every training example is a complete path window. No generated paths are
  # formed by joining windows or by treating parts of a path as independent.
  x <- array(NA_real_, dim = c(length(starts), ncol(values), length))
  for (i in seq_along(starts)) {
    x[i, , ] <- t(values[starts[i] + seq_len(length) - 1L, , drop = FALSE])
  }
  torch::torch_tensor(x, dtype = torch::torch_float(), device = device)
}

ddpm_update_ema <- function(ema_model, model, decay) {
  torch::with_no_grad({
    target <- ema_model$parameters
    current <- model$parameters
    for (i in seq_along(target)) {
      target[[i]]$mul_(decay)
      target[[i]]$add_(current[[i]], alpha = 1 - decay)
    }
  })
  invisible(NULL)
}

ddpm_predict_noise <- function(model, x, step, config) {
  features <- torch::torch_tensor(
    ddpm_time_features(rep(step, x$size(1L)), config$time_embedding_dimension),
    dtype = torch::torch_float(), device = x$device
  )
  model(x, features)
}

ddpm_draw_paths <- function(model, config, schedule, lower, upper,
                            number, seed, batch_size = 11L) {
  # A batch contains independent paths, with no cross-path normalization.
  # Group normalization acts inside each individual path. Drawing all fresh
  # Gaussian innovations from a fixed seed makes the entire bank reproducible.
  torch::torch_manual_seed(as.integer(seed))
  model$eval()
  result <- array(NA_real_, dim = c(number, config$path_length, length(config$series)))
  lower_tensor <- torch::torch_tensor(array(lower, c(1L, length(lower), 1L)))
  upper_tensor <- torch::torch_tensor(array(upper, c(1L, length(upper), 1L)))
  torch::with_no_grad({
    for (first in seq.int(1L, number, by = batch_size)) {
      last <- min(number, first + batch_size - 1L)
      count <- last - first + 1L
      x <- torch::torch_randn(c(count, length(config$series), config$path_length))
      for (step in rev(seq_len(config$diffusion_steps))) {
        noise <- ddpm_predict_noise(model, x, step, config)
        clean <- (x - sqrt(1 - schedule$alpha_bar[step]) * noise) /
          sqrt(schedule$alpha_bar[step])
        # Clipping is fixed from training extrema, before validation or testing.
        # It is applied to the clean-path prediction in the reverse kernel,
        # not as a data-dependent correction to the final evaluation bank.
        clean <- torch::torch_maximum(torch::torch_minimum(clean, upper_tensor), lower_tensor)
        x <- schedule$clean_coefficient[step] * clean +
          schedule$noisy_coefficient[step] * x
        if (step > 1L) {
          x <- x + sqrt(schedule$posterior_variance[step]) * torch::torch_randn_like(x)
        }
      }
      values <- torch::as_array(x)
      result[first:last, , ] <- aperm(values, c(1L, 3L, 2L))
    }
  })
  result
}
