# omicsflow_plate 主题 R 侧读取层（T8-A5）。
#
# 与 Python 侧 omicsflow/theme.py 读取同一份配置：
#   docs/design/theme/omicsflow_plate.json
# 不允许 R 端另写一套色板、字号或 cmap。make_figures.R 开头 source 本文件。
#
# 提供：
#   plate_theme_path()        配置 JSON 路径
#   plate_theme()             缓存后的主题 list
#   plate_palette()           色盲友好分类色板（固定顺序，≤8 色）
#   plate_color(name)         语义色（up/down/neutral/ink/muted/grid/spine/background）
#   plate_continuous_ramp(n)  唯一连续色板（米白 -> 砖红）
#   plate_diverging_ramp(n)   唯一发散色板（蓝 -> 纸白 -> 红）
#   plate_type_scale()        字号阶
#   plate_ggplot_theme()      ggplot2 统一主题（线宽/网格/坐标轴/字号）

.plate <- new.env()

.plate_find_root <- function() {
  # 优先环境变量；否则从当前目录向上查找含 docs/design/theme/ 的仓库根。
  env <- Sys.getenv("OMICSFLOW_ROOT", unset = "")
  if (nzchar(env)) return(normalizePath(env, mustWork = FALSE))
  dir <- getwd()
  for (i in seq_len(6)) {
    cand <- file.path(dir, "docs", "design", "theme", "omicsflow_plate.json")
    if (file.exists(cand)) return(normalizePath(dir, mustWork = FALSE))
    parent <- dirname(dir)
    if (identical(parent, dir)) break
    dir <- parent
  }
  normalizePath(getwd(), mustWork = FALSE)
}

.plate_root <- function() .plate_find_root()

plate_theme_path <- function() {
  file.path(.plate_root(), "docs", "design", "theme", "omicsflow_plate.json")
}

plate_theme <- function() {
  if (is.null(.plate$theme)) {
    .plate$theme <- jsonlite::fromJSON(plate_theme_path(), simplifyVector = FALSE)
  }
  .plate$theme
}

plate_palette <- function() {
  pal <- tolower(trimws(Sys.getenv("OMICSFLOW_PALETTE", unset = "default")))
  presets <- list(
    npg = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000"),
    lancet = c("#00468B", "#ED0000", "#42B6ED", "#0099B4", "#925E9F", "#FDAF91", "#AD002A", "#ADB6B6"),
    jama = c("#374E55", "#DF8F44", "#00A1D5", "#B24745", "#79AF97", "#6A6599", "#80796B", "#2F4F4F")
  )
  aliases <- c(nature = "npg", omicsflow = "default", omicsflow_plate = "default")
  if (pal %in% names(aliases)) pal <- unname(aliases[[pal]])
  if (pal %in% names(presets)) return(presets[[pal]])
  unlist(plate_theme()$colors$categorical, use.names = FALSE)
}

plate_color <- function(name) {
  plate_theme()$colors[[name]]
}

plate_continuous_ramp <- function(n = 100) {
  stops <- plate_theme()$colors$continuous$stops
  grDevices::colorRampPalette(stops)(n)
}

plate_diverging_ramp <- function(n = 100) {
  stops <- plate_theme()$colors$diverging$stops
  grDevices::colorRampPalette(stops)(n)
}

plate_type_scale <- function() {
  plate_theme()$type_scale
}

plate_line <- function() {
  plate_theme()$line
}

# ggplot2 统一主题：期刊编辑部风，去顶/右脊线，浅网格，无框图例。
plate_ggplot_theme <- function(base_size = NULL) {
  ts <- plate_type_scale()
  base_size <- base_size %||% ts$base
  th <- ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = ts$title, colour = plate_color("ink")),
      plot.subtitle = ggplot2::element_text(colour = plate_color("muted"), size = ts$subtitle),
      axis.line = ggplot2::element_line(colour = plate_color("spine"), linewidth = 0.4),
      axis.ticks = ggplot2::element_line(colour = plate_color("spine"), linewidth = 0.4),
      axis.text = ggplot2::element_text(colour = plate_color("ink"), size = ts$tick),
      axis.title = ggplot2::element_text(colour = plate_color("ink"), size = ts$axis_label),
      legend.title = ggplot2::element_text(face = "bold", size = ts$legend),
      legend.text = ggplot2::element_text(size = ts$legend),
      legend.key.size = grid::unit(0.4, "cm"),
      legend.frame = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )
  th
}
