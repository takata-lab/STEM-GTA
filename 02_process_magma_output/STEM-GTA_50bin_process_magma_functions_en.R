# ------------------------------------------------------------------
# The plotting functions in this file operate on Stereo-seq (MOSTA) spatial
# bins (e.g. bin50: a grid unit that may contain multiple cells, as given by
# annot$spatial_1, spatial_2). They are not designed for single-cell bins.
# ------------------------------------------------------------------

library(ggplot2)
library(patchwork)
library(stringr)
library(RColorBrewer)
library(tidyverse)
library(anndata)
library(data.table)

# Read a MAGMA gsa.out file, starting from the header row
# (the row containing skipString, "VARIABLE" by default).
# Args:
#   filename:   path to the MAGMA gsa.out file
#   skipString: string used to locate the header row (default "VARIABLE").
#               Allows for extra lines before the header in the file.
# Returns:
#   a data.table (the result of fread)
read_magma_gsa <- function(filename, skipString= "VARIABLE") {
  fread(filename, skip = skipString)
}

# Read a MAGMA gsa.out file, drop rows with NA NGENES or P, compute
# -log10(P), and classify mlog10p into deciles.
# Args:
#   filename: path to the MAGMA gsa.out file
# Returns:
#   the result of read_magma_gsa with two columns added:
#   mlog10p (-log10 of P) and DecileP (decile label, "01_decile" to "10_decile")
# Note:
#   If mlog10p contains many tied values, the decile breakpoints may end up
#   duplicated, which would silently produce fewer than 10 deciles.
#   The function stops with an error if any duplicated breakpoints are found.
load_magma_decile <- function(filename) {
  # Read the MAGMA gsa.out file, drop rows with missing NGENES or P, and add -log10(P).
  df <- read_magma_gsa(filename) %>% filter(!is.na(NGENES)) %>% filter(!is.na(P)) %>%
    mutate(mlog10p = -log10(P))
  # Compute the decile breakpoints.
  breaks <- quantile(df$mlog10p, probs = seq(0, 1, 0.1))
  
  # Check whether duplicated breakpoints would coarsen the deciles.
  breaks_unique <- unique(breaks)
  if (length(breaks_unique) < length(breaks)) {
    stop("mlog10p_decile(): cannot compute deciles. mlog10p may contain too many tied values; please check the distribution.")}

  # Add the decile column and return.
  Decilelevels <- str_c(str_pad(1:10, 2, pad = "0"), "_decile")
  df <- df %>% mutate(DecileP= cut(mlog10p, breaks, labels = Decilelevels, include.lowest = TRUE))
  return(df)
  }

# Join decile-classified MAGMA results (ddf) with spatial annotation (annodf),
# and plot DecileP as a tile heatmap on the tissue section.
# Args:
#   df:       data.frame with a DecileP column, from load_magma_decile()
#   annodf:    data.frame with spatial coordinates (spatial_1, spatial_2) and a VARIABLE column
#   limit:     display range for the DecileP color scale; values outside this range are
#              clipped (oob = scales::squish)
#   xflip:     if TRUE, flip the x-axis (spatial_1) left-right
#   yflip:     if TRUE, flip the y-axis (spatial_2) top-bottom
#   naColor:   color for bins present in annodf but missing from DecileP (NA)
#   legendPos: legend.position
# Returns:
#   a ggplot object

myGGtile <- function(df, annodf, limit=c(4,9), xflip= FALSE, yflip= FALSE, naColor= "#F2F2F2", legendPos= "bottom"){
  # Sanity check: normally every VARIABLE in df should have a matching spatial annotation.
  # If not, those rows have no coordinates and will silently be dropped from the plot.
  missing_in_annot <- setdiff(df$VARIABLE, annodf$VARIABLE)
  if(length(missing_in_annot) > 0){
      warning(sprintf(
          "%d VARIABLE(s) in df have no matching spatial annotation in annodf and will not be plotted. Example(s): %s",
          length(missing_in_annot),
          paste(head(missing_in_annot, 5), collapse = ", ")
      ))
  }

  # Keep bins present in annodf even if they have no Decile value.
  ddf <- df %>% full_join(annodf, by= "VARIABLE")
  
  # Compute the aspect ratio.
  asRatio <- {max(annodf$spatial_2) - min(annodf$spatial_2)} / {max(annodf$spatial_1) - min(annodf$spatial_1)}
  
  # Convert DecileP to a factor.
  Decilelevels <- str_c(str_pad(1:10, 2, pad = "0"), "_decile")
  ddf <- ddf %>% mutate(DecileP= factor(DecileP, levels=  Decilelevels))

  # Convert the flip flags to multipliers.
  # xflip=TRUE: flip left-right (negate spatial_1) / yflip=TRUE: flip top-bottom (negate spatial_2)
  xmult <- if (xflip) -1 else 1
  ymult <- if (yflip) -1 else 1

  # Flip x/y as needed, set the Decile color range, and draw the plot.
  gg <- ddf %>%
        ggplot(aes(x= spatial_1* xmult, y= spatial_2* ymult, fill= as.numeric(DecileP))) +
         geom_tile() +
         scale_fill_gradientn("DecileP", colors= brewer.pal(9, "YlOrRd"), limits= limit, oob= scales::squish, na.value= naColor) +
         theme_void() + theme(legend.position= legendPos, aspect.ratio= asRatio)
  return(gg)
  }
# Plot tissue annotation regions as colored tiles over spatial coordinates.
# Args:
#   annodf:    data.frame with spatial coordinates (spatial_1, spatial_2) and an annotation column
#   colors:    named vector of colors for each annotation category (names = annotation labels)
#   xflip:     if TRUE, flip the x-axis (spatial_1) left-right
#   yflip:     if TRUE, flip the y-axis (spatial_2) top-bottom
#   naColor:   color for bins where annotation is NA
#   legendPos: legend.position
# Returns:
#   a ggplot object
myTissueTile <- function(annodf, colors, xflip = FALSE, yflip = FALSE, naColor= "#F2F2F2", legendPos= "bottom"){
  # Compute the aspect ratio.
  asRatio <- {max(annodf$spatial_2)-min(annodf$spatial_2)} /{max(annodf$spatial_1)-min(annodf$spatial_1)}

  # Convert the flip flags to multipliers.
  # xflip=TRUE: flip left-right (negate spatial_1) / yflip=TRUE: flip top-bottom (negate spatial_2)
  xmult <- if (xflip) -1 else 1
  ymult <- if (yflip) -1 else 1

  # Flip x/y as needed, set the annotation colors, and draw the plot.
  gg <- annodf %>%
        ggplot(aes(x= spatial_1* xmult, y= spatial_2* ymult, fill=annotation)) +
         geom_tile() +
         scale_fill_manual(values=colors, na.value= naColor) +
         theme_void() + theme(legend.position = legendPos, aspect.ratio = asRatio) #+
#         guides(fill= guide_legend(nrow = 1))
                
  return(gg)
  }
  
# Save a ggplot object as a jpeg image.
# Args:
#   ggg:            the ggplot object to save
#   outputfilename: output jpeg file path
#   wide:           image width (px)
#   high:           image height (px)
# Returns:
#   NULL (invisibly)
myjpegPlot <- function(ggg, outputfilename, wide= 1000, high= 700 ){
  jpeg(outputfilename, width= wide, height= high)
    on.exit(dev.off())
    plot(ggg)
    invisible(NULL)
  }