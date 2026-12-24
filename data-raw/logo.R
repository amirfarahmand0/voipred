# Draws the hex logo of voipred, man/figures/logo.png, from the package root:
#   Rscript data-raw/logo.R
# The logo shows a decision curve (the model, treat all, treat none) with a few
# plausible versions of the model's curve around it, which is the uncertainty
# that value of information analysis measures.
library(ggplot2)

navy  <- "#14273f"
teal  <- "#2ec4b6"
coral <- "#ff6b6b"
sand  <- "#e9edf2"

hexagon <- function(r) {
  a <- seq(90, 390, by = 60) * pi / 180
  data.frame(x = r * cos(a), y = r * sin(a))
}

# from the scale of the plot (threshold 0 to 1, net benefit) to the hexagon
px <- function(t) -0.64 + 1.28 * t
py <- function(nb) -0.10 + 0.76 * nb

t <- seq(0, 1, length.out = 200)
model <- function(t, d = 0) (0.88 * exp(-3.1 * t) - 0.02) * (1 + d * t * 2.2) + d * 0.22 * t
curve_model <- data.frame(x = px(t), y = py(model(t)))
shifts <- c(-0.6, -0.4, -0.2, 0.2, 0.4, 0.6)
draws <- do.call(rbind, lapply(seq_along(shifts), function(i)
  data.frame(x = px(t), y = py(model(t, shifts[i])), draw = i)))
ribbon <- data.frame(x = px(t), lower = py(model(t, min(shifts))),
                     upper = py(model(t, max(shifts))))
t_all <- seq(0, 0.42, length.out = 50)
treat_all <- data.frame(x = px(t_all), y = py(0.88 - 2.55 * t_all))
grid_h <- data.frame(y = py(c(0.3, 0.6, 0.9)))
grid_v <- data.frame(x = px(c(0.25, 0.5, 0.75)))

logo <- ggplot() +
  geom_polygon(data = hexagon(1), aes(x, y), fill = teal) +
  geom_polygon(data = hexagon(0.945), aes(x, y), fill = navy) +
  geom_segment(data = grid_h, aes(x = px(0), xend = px(1), y = y, yend = y),
               colour = "white", alpha = 0.07, linewidth = 0.5) +
  geom_segment(data = grid_v, aes(x = x, xend = x, y = py(-0.19), yend = py(0.97)),
               colour = "white", alpha = 0.07, linewidth = 0.5) +
  geom_ribbon(data = ribbon, aes(x, ymin = lower, ymax = upper), fill = teal, alpha = 0.2) +
  geom_line(data = draws, aes(x, y, group = draw), colour = teal, alpha = 0.6,
            linewidth = 0.5) +
  geom_segment(aes(x = px(0), xend = px(1), y = py(0), yend = py(0)), colour = sand,
               linewidth = 0.9, lineend = "round") +
  geom_line(data = treat_all, aes(x, y), colour = coral, linewidth = 1.3, lineend = "round") +
  geom_line(data = curve_model, aes(x, y), colour = teal, linewidth = 1.9, lineend = "round") +
  annotate("text", x = 0, y = -0.53, label = "voipred", colour = "white",
           family = "Inter", fontface = "bold", size = 12.5) +
  coord_fixed(xlim = c(-0.87, 0.87), ylim = c(-1, 1), expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = "transparent", colour = NA),
        plot.margin = margin(0, 0, 0, 0))

dir.create("man/figures", recursive = TRUE, showWarnings = FALSE)
ggsave("man/figures/logo.png", logo, width = 1.74 * 2, height = 2 * 2, dpi = 300,
       bg = "transparent")
