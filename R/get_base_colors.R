#' Get Standard Color Palette
#' @export
get_base_colors <- function() {
  c("#00A087FF", "#E64B35FF", "#F39C12FF", "#3C5488FF", "#4DBBD5FF", 
    "#F39B7FFF", "#8491B4FF", "#91D1C2FF", "#DC0000FF", "#7E6148FF", "#B09C85FF")
}

#' Setup Group Colors
#' @param phenotype Phenotype data frame
#' @param base_colors Base color palette
#' @return A list containing group color information
#' @keywords internal
setup_group_colors <- function(phenotype, base_colors = get_base_colors()) {
  has_groups <- "group" %in% names(phenotype) && !all(is.na(phenotype$group))
  
  if (has_groups) {
    group_levels <- levels(factor(phenotype$group))
    n_groups <- length(group_levels)
    group_palette <- rep(base_colors, length.out = n_groups)
    names(group_palette) <- group_levels
    group_colors <- group_palette[factor(phenotype$group)]
  } else {
    group_palette <- "black"
    group_colors <- "black"
  }
  
  list(
    has_groups = has_groups,
    group_levels = if (has_groups) group_levels else NULL,
    group_palette = group_palette,
    group_colors = group_colors,
    n_groups = if (has_groups) n_groups else 0
  )
}