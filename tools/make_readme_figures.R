# Draws the three figures of README.md into man/figures/.
# usage: Rscript tools/make_readme_figures.R   (from the package directory, package installed)
library(atdc)
fit <- atdc(load_example(), seed = 0)
draw <- function(name, width, height, expr) {
  grDevices::png(file.path("man", "figures", paste0(name, ".png")), width = width, height = height,
                 units = "in", res = 110)
  on.exit(grDevices::dev.off())
  force(expr)
}
draw("quickstart_tree", 6.4, 4.4, plot_tree(fit))
draw("quickstart_path", 6.4, 4.4, plot_path(fit))
draw("quickstart_clusters", 5.6, 5.0, plot_clusters(fit))
