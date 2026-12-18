if (!require("tidyverse")){
  install.packages("tidyverse", repos="http://cran.us.r-project.org")
  library("tidyverse")
}

if (!require("ggplot2")){
  install.packages("ggplot2", repos="http://cran.us.r-project.org")
  library("ggplot2")
}

if (!require("ggbeeswarm")){
  install.packages("ggbeeswarm", repos="http://cran.us.r-project.org")
  library("ggbeeswarm")
}

if (!require("optparse")){
  install.packages("optparse", repos="http://cran.us.r-project.org")
  library("optparse")
}


get_args <- function(){
  option_list <- list( 
    make_option(c("-i", "--input_file"),
                help=paste0("A CSV file with the following columns: ",
                            "input_file, hostile_index, dataset, ",
                            "metadata_file, column_to_use, name_for_plot, ",
                            "jitter_width, no_dotted_line. ",
                            "Column descriptions can be found in", 
                            "`Plot_benchmarked_reads_breakdown.R` arguments.")),
    make_option(c("-o", "--output_plot"), 
                help="The path to create the output plot")
    
  )
  opt <- parse_args(OptionParser(option_list=option_list))
  return (opt)
}


# Default jitter width (percent host) for datasets with no jitter_width in the metadata
DEFAULT_JITTER_WIDTH <- 1


read_breakdown <- function(meta.row){
  # Reads one HoMi reads breakdown file and adds the true percent host and the dataset labels.
  # The true percent host comes from the sample name (for example 66_perc_host_1 or 97).
  # If column_to_use is set, it comes from that column of metadata_file. That column gives the
  # percent of microbial reads, so the true percent host is 100 minus that value.
  df <- read.csv(meta.row$input_file)
  df <- dplyr::rename(df, sample_name=X)
  df$sample_name <- as.character(df$sample_name)
  df$Percent.host <- df$Percent.host*100

  if (is.na(meta.row$column_to_use) || meta.row$column_to_use == ""){
    df$true_percent_host <- df$sample_name %>%
      gsub(pattern="_perc_host_\\d+", replacement="") %>%
      as.numeric()
  } else {
    dataset.metadata <- read.csv(meta.row$metadata_file)
    dataset.metadata$Sample <- as.character(dataset.metadata$Sample)
    microbial <- dataset.metadata[[meta.row$column_to_use]]
    names(microbial) <- dataset.metadata$Sample
    df$true_percent_host <- 100 - microbial[df$sample_name]
  }

  jitter.width <- ifelse(is.na(meta.row$jitter_width), DEFAULT_JITTER_WIDTH, meta.row$jitter_width)
  df$plot_x <- df$true_percent_host + runif(nrow(df), -jitter.width, jitter.width)
  df$dataset <- meta.row$dataset
  df$hostile_index <- meta.row$hostile_index
  df$no_dotted_line <- isTRUE(as.logical(meta.row$no_dotted_line))
  return (df[c("sample_name", "true_percent_host", "plot_x", "Percent.host",
               "dataset", "hostile_index", "no_dotted_line")])
}


main <- function(){
  args <- get_args()
  set.seed(42)
  meta.df <- read.csv(args$input_file, fileEncoding="UTF-8-BOM", stringsAsFactors=FALSE)

  big.data <- dplyr::bind_rows(lapply(seq_len(nrow(meta.df)),
                                      function(i) read_breakdown(meta.df[i, ])))
  big.data$dataset <- factor(big.data$dataset, levels=unique(meta.df$dataset))

  # The dashed 1:1 line shows a perfect result. Datasets with no_dotted_line=TRUE do not get it.
  abline.df <- big.data %>%
    dplyr::distinct(dataset, no_dotted_line) %>%
    dplyr::filter(!no_dotted_line)

  p <- ggplot(big.data,
              mapping=aes(x=plot_x,
                          y=Percent.host,
                          color=hostile_index)) +
    geom_point(size=3, alpha=0.8) +
    geom_smooth(mapping=aes(x=true_percent_host), method="lm", formula=y ~ x) +
    theme_bw(base_size=22) +
    coord_cartesian(xlim=c(-5, 105), ylim=c(-5, 105)) +
    labs(x="True percent host reads", y="Recovered percent host reads") +
    facet_grid(cols=vars(dataset),
               labeller=label_wrap_gen(10)) +
    geom_abline(data=abline.df,
                aes(slope=1, intercept=0),
                linetype="dashed",
                color="black")

  ggsave(args$output_plot, p, width=6*nlevels(big.data$dataset), height=8, limitsize=FALSE)
}


main()
