library(ComplexHeatmap)
library(circlize)
library(grid)
library(data.table)
library(stringr)

#* 细胞类型特异性调控靶基因、caQTL / eQTL 共定位与 CMS 综合热图（coloc 默认先验）。
#* 双层排版：上层 预测靶基因 + caQTL + CMS，下层 eQTL；无数据格子画斜线，与零值区分。
#* 由同名 pipe 按 conf 传入参数

#* =====参数=====
args <- commandArgs(trailingOnly = TRUE)
arg_value <- sub("^--[^=]+=", "", args)
names(arg_value) <- sub("^--([^=]+)=.*$", "\\1", args)
matrix_file <- arg_value[["matrix"]]
column_file <- arg_value[["column"]]
row_file <- arg_value[["row"]]
cms_file <- arg_value[["cms"]]
font_dir <- arg_value[["font-dir"]]
output_file <- arg_value[["output"]]
column_rot <- as.numeric(arg_value[["column-rot"]])                #* 列标签旋转角度

#* =====字体=====
arial <- grDevices::Type1Font("Arial", file.path(
  font_dir, c("Arial.afm", "Arial-Bold.afm", "Arial-Italic.afm", "Arial-BoldItalic.afm")))
grDevices::pdfFonts(Arial = arial)

#* =====读取绘图源数据=====
df1 <- fread(matrix_file, sep = "\t", data.table = FALSE)
df2 <- fread(column_file, sep = "\t", data.table = FALSE)
df3 <- fread(row_file, sep = "\t", data.table = FALSE)
df4 <- fread(cms_file, sep = "\t", data.table = FALSE)
knitr::kable(head(df1))

df3 <- df3[order(df3$column_order), ]
window <- df3$signal_id
gene <- str_extract(df3$figure_label, "^[^ ]+")
position <- str_remove(df3$figure_label, "^[^ ]+ ")
row_label <- parse(text = sprintf('italic("%s")~"%s"', gene, position))

pick <- function(block) df2$block == block
to_matrix <- function(block, column) {
  cols <- df2[pick(block), ]
  key <- paste0(cols$dataset_short, "|", cols$cell_type)
  piece <- df1[df1$block == block, ]
  out <- matrix(NA, nrow = length(window), ncol = length(key), dimnames = list(window, key))
  out[cbind(piece$signal_id, paste0(piece$dataset_short, "|", piece$cell_type))] <- piece[[column]]
  out
}
slice_of <- function(block) {
  key <- df2$dataset_short[pick(block)]
  factor(key, levels = unique(key))
}
label_of <- function(block) df2$cell_type_label[pick(block)]
numeric_of <- function(block) {
  m <- to_matrix(block, "value"); storage.mode(m) <- "numeric"
  m[to_matrix(block, "status") == "no data"] <- NA
  m
}

#* =====配色与尺寸=====
posterior_colors <- colorRamp2(c(0, 0.5, 1), c("white", "#FB6A4A", "#67000D"))
status_colors <- c("target with a functional link" = "#FFE11A",
                   "target by promoter proximity only" = "#FFF2A8",
                   "no target found" = "#3F2B5B",
                   "target search not possible" = "#8A8A8A",
                   "no colocalization" = "white",
                   "no data" = "white")
cms_colors <- c("2" = "#0B4B8F", "1" = "#5B97D6", "0" = "#DDEFFC")
bar_colors <- c(target = "#EFEBC4", qtl = "#EFC9C9", cms = "#C6E0EA")
cell <- unit(2, "mm")
row_size <- 6
column_size <- 5
slice_size <- 6.5
group_size <- 7
grid_gp <- gpar(col = "black", lwd = 0.25)

m_star <- to_matrix("target", "has_nominal_eqtl_support")
m_eqtl <- numeric_of("eqtl")
m_caqtl <- numeric_of("caqtl")
s_target <- to_matrix("target", "status")
m_target <- matrix(match(s_target, names(status_colors)), nrow = nrow(s_target),
                   dimnames = dimnames(s_target))
score_target <- matrix(c("target with a functional link" = 1,
                         "target by promoter proximity only" = 0.5,
                         "no target found" = 0.25,
                         "target search not possible" = 0.25)[s_target],
                       nrow = nrow(s_target), dimnames = dimnames(s_target))
anchor <- df2$dataset_short[pick("caqtl")] %in% c("FUSION", "CASCADE")
m_anchor <- m_caqtl[, anchor, drop = FALSE]

#* =====聚类（与主图一致；列聚类树不绘制）=====
fill0 <- function(m) replace(m, is.na(m), 0)
tree <- function(x, weight) reorder(as.dendrogram(hclust(dist(x))), weight, agglo.FUN = mean)
row_cluster <- function(m) {
  x <- fill0(m_anchor[rownames(m), , drop = FALSE])
  tree(x, -rowMeans(x))
}
column_cluster <- function(score) function(m) {
  x <- t(fill0(score[, rownames(m), drop = FALSE]))
  tree(x, rowMeans(x))
}

#* 无数据格子画一条对角斜线
hatch <- function(m) function(j, i, x, y, width, height, fill) {
  if (is.na(m[i, j])) {
    grid.segments(x - width / 2, y - height / 2, x + width / 2, y + height / 2, gp = grid_gp)
  }
}

#* 切片标题文字透明：只占位，色块与文字在出图后统一绘制
body <- function(m, split, score, name, col, fun) {
  Heatmap(m, name = name, column_labels = label_of(name), col = col, na_col = "white", rect_gp = grid_gp,
          width = cell * ncol(m), height = cell * length(window),
          cluster_rows = FALSE, cluster_columns = column_cluster(score),
          column_dend_reorder = FALSE, cluster_column_slices = FALSE, show_column_dend = FALSE,
          column_split = split, column_gap = unit(0.9, "mm"),
          column_title = levels(split),
          column_title_gp = gpar(fontsize = slice_size, fontfamily = "Arial", col = "transparent"),
          column_names_side = "bottom", column_names_rot = column_rot,
          column_names_gp = gpar(fontsize = column_size, fontfamily = "Arial"),
          show_row_names = FALSE, show_heatmap_legend = FALSE, cell_fun = fun)
}
row_anchor <- function(name) Heatmap(
  m_anchor, name = name, rect_gp = gpar(type = "none"), col = posterior_colors, na_col = NA,
  width = unit(0.1, "mm"), height = cell * length(window),
  cluster_rows = row_cluster, row_dend_reorder = FALSE, row_dend_width = unit(6, "mm"),
  row_dend_gp = gpar(lwd = 0.5), cluster_columns = FALSE, show_column_names = FALSE,
  column_title = " ", column_title_gp = gpar(fontsize = slice_size),
  row_labels = row_label, row_names_side = "left",
  row_names_gp = gpar(fontsize = row_size, fontfamily = "Arial"), show_heatmap_legend = FALSE)

p_target <- body(m_target, slice_of("target"), score_target, "target",
                 setNames(status_colors, seq_along(status_colors)),
                 function(j, i, x, y, width, height, fill) {
                   if (s_target[i, j] %in% "no data") {
                     grid.segments(x - width / 2, y - height / 2, x + width / 2, y + height / 2, gp = grid_gp)
                   }
                   if (isTRUE(as.logical(m_star[i, j]))) {
                     grid.text("*", x, y - unit(0.35, "mm"),
                               gp = gpar(fontsize = 6.5, fontfamily = "Arial"))
                   }
                 })
p_caqtl <- body(m_caqtl, slice_of("caqtl"), m_caqtl, "caqtl", posterior_colors, hatch(m_caqtl))
p_eqtl <- body(m_eqtl, slice_of("eqtl"), m_eqtl, "eqtl", posterior_colors, hatch(m_eqtl))

#* CMS：深蓝 候选基因重叠，中蓝 仅窗口重叠，浅蓝 无重叠
population <- unique(df4$population)
region <- df4$geographic_region[match(population, df4$population)]
m_cms <- matrix(0, nrow = length(window), ncol = length(population), dimnames = list(window, region))
m_cms[cbind(match(df4$signal_id, window), match(df4$population, population))] <- df4$evidence_level
storage.mode(m_cms) <- "character"
p_cms <- Heatmap(m_cms, name = "cms", col = cms_colors, rect_gp = grid_gp,
                 width = cell * ncol(m_cms), height = cell * length(window),
                 cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE,
                 column_title = " ", column_title_gp = gpar(fontsize = slice_size),
                 column_names_side = "bottom", column_names_rot = column_rot,
                 column_names_gp = gpar(fontsize = column_size, fontfamily = "Arial"),
                 show_heatmap_legend = FALSE)

upper <- row_anchor("row_upper") + p_target + p_caqtl + p_cms
lower <- row_anchor("row_lower") + p_eqtl
upper_gap <- unit(c(1, 3, 3), "mm")

#* =====图例=====
legend_gp <- list(title_gp = gpar(fontsize = slice_size, fontfamily = "Arial"),
                  labels_gp = gpar(fontsize = slice_size - 0.5, fontfamily = "Arial"),
                  grid_height = unit(3, "mm"), grid_width = unit(3, "mm"))
hatched_key <- function(x, y, w, h) {
  grid.rect(x, y, w, h, gp = gpar(fill = "white", col = "black", lwd = 0.4))
  grid.segments(x - w / 2, y - h / 2, x + w / 2, y + h / 2, gp = gpar(col = "black", lwd = 0.4))
}
# 在空设备上构建并测量图例，不在工作目录留下 Rplots.pdf
grDevices::pdf(NULL)
legend <- packLegend(
  do.call(Legend, c(list(title = "CMS signal", labels = c("Gene overlap", "Window overlap", "No overlap"),
                         legend_gp = gpar(fill = cms_colors)), legend_gp)),
  do.call(Legend, c(list(col_fun = posterior_colors, title = "Maximum PP.H4", at = c(0, 0.5, 1),
                         legend_height = unit(16, "mm"), legend_gp = gpar(col = NA)),
                    legend_gp[1:2])),
  do.call(Legend, c(list(labels = "No data", graphics = list(hatched_key)), legend_gp)),
  do.call(Legend, c(list(title = "Predicted target gene",
                         labels = c("Functional link", "Promoter proximity", "No target identified",
                                    "Target not assessable", "No colocalization"),
                         legend_gp = gpar(fill = status_colors[1:5]), border = "black"), legend_gp)),
  do.call(Legend, c(list(labels = expression("Nominal eQTL (" * italic(p) < 0.05 * ")"),
                         type = "points", pch = "*",
                         legend_gp = gpar(col = "black"), background = "white"), legend_gp)),
  gap = unit(4, "mm"))

#* =====尺寸：先在空设备上量出两层的实际宽高=====
group_mm <- 4
measure <- function(ht, gap) {
  grDevices::pdf(NULL)
  on.exit(dev.off())
  drawn <- draw(ht, ht_gap = gap, padding = unit(c(1, 1, group_mm, 1), "mm"))
  c(convertWidth(ComplexHeatmap:::width(drawn), "mm", valueOnly = TRUE),
    convertHeight(ComplexHeatmap:::height(drawn), "mm", valueOnly = TRUE))
}
size_upper <- measure(upper, upper_gap)
size_lower <- measure(lower, unit(1, "mm"))
legend_mm <- c(convertWidth(ComplexHeatmap:::width(legend), "mm", valueOnly = TRUE),
               convertHeight(ComplexHeatmap:::height(legend), "mm", valueOnly = TRUE))
grDevices::dev.off()
left_mm <- max(size_upper[1], size_lower[1])
width_mm <- left_mm + 4 + legend_mm[1] + 4
height_mm <- max(size_upper[2] + size_lower[2] + 4, legend_mm[2] + 8)

#* =====出图=====
grDevices::pdf(output_file, width = width_mm / 25.4, height = height_mm / 25.4,
               family = "Arial", useDingbats = FALSE, onefile = FALSE)
grid.newpage()
# 两层左对齐，各自视口宽度等于实测宽度
place <- function(ht, gap, size, top_mm) {
  pushViewport(viewport(x = unit(0, "mm"), y = unit(height_mm - top_mm, "mm"),
                        width = unit(size[1], "mm"), height = unit(size[2], "mm"),
                        just = c("left", "top")))
  drawn <- draw(ht, ht_gap = gap, padding = unit(c(1, 1, group_mm, 1), "mm"), newpage = FALSE)
  upViewport()
  drawn
}
ht_upper <- place(upper, upper_gap, size_upper, 0)
ht_lower <- place(lower, unit(1, "mm"), size_lower, size_upper[2] + 4)

# 记录每个切片标题区在设备上的位置（英寸）
extent <- list()
record <- function(name, slice, label) {
  decorate_column_title(name, {
    lo <- deviceLoc(unit(0, "npc"), unit(0, "npc"))
    hi <- deviceLoc(unit(1, "npc"), unit(1, "npc"))
    extent[[length(extent) + 1]] <<- list(name = name, label = label,
      x0 = as.numeric(lo$x), y0 = as.numeric(lo$y), x1 = as.numeric(hi$x), y1 = as.numeric(hi$y))
  }, slice = slice)
}
for (name in c("target", "caqtl", "eqtl")) {
  split <- slice_of(name)
  for (k in seq_along(levels(split))) record(name, k, levels(split)[k])
}
record("cms", 1, "")
extent <- rbindlist(extent)
upViewport(0)

group <- list(list("target", "Predicted regulatory target genes", bar_colors[["target"]]),
              list("caqtl", "EaGenes and caQTL colocalization", bar_colors[["qtl"]]),
              list("eqtl", "EaGenes and eQTL colocalization", bar_colors[["qtl"]]),
              list("cms", "CMS", bar_colors[["cms"]]))
line_in <- group_mm / 25.4
for (item in group) {
  e <- extent[extent$name == item[[1]], ]
  x0 <- min(e$x0); x1 <- max(e$x1); y0 <- min(e$y0); y1 <- max(e$y1)
  # 各组色块等高；CMS 只有一行标题，居中
  top <- y1 + line_in
  grid.rect(unit(x0, "in"), unit(y0, "in"), unit(x1 - x0, "in"), unit(top - y0, "in"),
            just = c("left", "bottom"), gp = gpar(fill = item[[3]], col = NA))
  if (item[[1]] == "cms") {
    grid.text(item[[2]], unit((x0 + x1) / 2, "in"), unit((y0 + top) / 2, "in"),
              gp = gpar(fontsize = group_size, fontfamily = "Arial"))
  } else {
    grid.text(item[[2]], unit((x0 + x1) / 2, "in"), unit(y1 + line_in / 2, "in"),
              gp = gpar(fontsize = group_size, fontfamily = "Arial"))
    for (r in seq_len(nrow(e))) {
      grid.text(e$label[r], unit((e$x0[r] + e$x1[r]) / 2, "in"), unit((e$y0[r] + e$y1[r]) / 2, "in"),
                gp = gpar(fontsize = slice_size, fontfamily = "Arial"))
    }
  }
}
draw(legend, x = unit(left_mm + 4, "mm"), y = unit(height_mm - group_mm - 4, "mm"),
     just = c("left", "top"))
dev.off()

cat("[OK]", output_file, "\n")
