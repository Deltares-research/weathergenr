# Draws vignettes/figures/haughton_basin.png, the map in the Getting Started article.
#
#   Rscript tools/build_haughton_map.R [output file]
#
# Outlines: Queensland Government, "Drainage basins" and "Drainage basin sub
# areas" (CC BY 4.0), read from the public map service. The land is the union of
# the drainage basins. Needs sf, ggplot2, ggspatial, maps and patchwork, which
# are not dependencies of the package.

library(sf)
library(ggplot2)
sf_use_s2(FALSE)

out <- commandArgs(trailingOnly = TRUE)
out <- if (length(out)) out[1] else "vignettes/figures/haughton_basin.png"
view <- c(xmin = 146.05, ymin = -20.55, xmax = 147.6, ymax = -19.05)

query <- function(layer, ...) {
  service <- "https://spatial-gis.information.qld.gov.au/arcgis/rest/services/InlandWaters/DrainageBasins/MapServer/"
  args <- c(..., outFields = "*", outSR = "4326", f = "geojson")
  args <- paste(names(args), vapply(args, utils::URLencode, "", reserved = TRUE), sep = "=", collapse = "&")
  st_make_valid(st_read(paste0(service, layer, "/query?", args), quiet = TRUE))
}
river <- query(2, where = "sub_name = 'Haughton River'")
land <- query(1, where = "1=1", geometry = paste(view, collapse = ","), geometryType = "esriGeometryEnvelope",
              inSR = "4326", spatialRel = "esriSpatialRelIntersects")
stopifnot(nrow(river) == 1, nrow(land) >= 1)

cells <- expand.grid(x = c(146.5, 146.75, 147, 147.25), y = c(-19.5, -19.75, -20))
cells$id <- seq_len(nrow(cells))
places <- data.frame(name = c("Townsville", "Giru"), x = c(146.82, 147.11), y = c(-19.26, -19.51))

basin <- ggplot() +
  geom_sf(data = st_union(land), fill = "grey95", colour = "grey60", linewidth = 0.3) +
  geom_sf(data = river, fill = "#cfe3f1", colour = "#1f5f8b", linewidth = 0.6) +
  geom_tile(data = cells, aes(x, y), width = 0.25, height = 0.25, fill = NA, colour = "grey35", linewidth = 0.4) +
  geom_text(data = cells, aes(x - 0.1, y - 0.095, label = id), colour = "grey35", size = 3.5) +
  geom_point(data = places, aes(x, y), size = 1.5) +
  geom_text(data = places, aes(x, y, label = name), hjust = c(1.12, 1.25), size = 3.3) +
  annotate("text", x = 147.32, y = -19.15, label = "Coral Sea", fontface = "italic", colour = "#5b7f95", size = 3.5) +
  ggspatial::annotation_scale(location = "br", width_hint = 0.25) +
  coord_sf(xlim = view[c("xmin", "xmax")], ylim = view[c("ymin", "ymax")], expand = FALSE) +
  scale_x_continuous(breaks = seq(146.25, 147.5, 0.25)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.background = element_rect(fill = "#eaf2f6"), panel.grid = element_blank())

world <- map_data("world")
australia <- ggplot(world, aes(long, lat, group = group)) +
  geom_polygon(fill = "grey85", colour = "grey60", linewidth = 0.15) +
  annotate("point", x = 146.8, y = -19.75, colour = "#c0392b", size = 2) +
  coord_quickmap(xlim = c(112, 155), ylim = c(-44, -9), expand = FALSE) +
  theme_void() +
  theme(panel.background = element_rect(fill = "white", colour = "grey60"))

figure <- basin + patchwork::inset_element(australia, left = 0.005, bottom = 0.005, right = 0.25, top = 0.25)
ggsave(out, figure, width = 6.5, height = 5.6, dpi = 150, bg = "white")
