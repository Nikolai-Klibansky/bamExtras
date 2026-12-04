#' Get output of ADMB `cor` file and create r data frame

#' Get output of ADMB `cor` file and create r data frame, and compute CV for each parameter.
#' @param cor_file Path to `cor` file, including `cor` file name
#' @param cor_obj `cor` file read in as a character vector with `readLines(con=cor_file)`
#' @param return_type If set to "data", the function will just return the main data matrix from the cor file. If set to "all", the function will also return the logarithm of the determinant of the hessian as log_det_hessian.
#' @returns Data frame of ADMB `cor` file, or list of `data` and `log_det_hessian` objects.
#' @keywords bam stock assessment fisheries
#' @author Nikolai Klibansky
#' @export
#' @examples
#' \dontrun{
#' }
#'
get_cor <- function(cor_file, cor_obj=NULL, return_type="data"){
  if(is.null(cor_obj)){
  cor_obj <- readLines(con=cor_file)
  }
    a <- cor_obj
    b <- stringr::str_squish(a) # remove leading and trailing whitespace, and reduce internal whitespace to single space
    # Get the logarithm of the determinant of the hessian
    log_det_hessian <- as.numeric(strsplit(b[1]," = ")[[1]][2])
    c <- b[-1]
    cor_columnnames <- unlist(strsplit(c[1],split=" "))
    cor_rownames <- cor_columnnames[!cor_columnnames%in%c("index","name","value","std.dev")]
    M_cor <- matrix(NA,nrow=length(cor_rownames),ncol=length(cor_columnnames),dimnames=list(cor_rownames,cor_columnnames))
    for(i in 1:(length(c)-1)){
      vals_i <- unlist(strsplit(c[i+1],split=" "))
      M_cor[i,1:length(vals_i)] <- vals_i
    }
    data <- as.data.frame(M_cor)

    # Convert most columns to numeric values
    cor_columnnames_numeric <- cor_columnnames[cor_columnnames!="name"]
    for(col_i in cor_columnnames_numeric){
      data[,col_i] <- as.numeric(as.character(data[,col_i]))
    }
    data$CV <- data$std.dev/data$value
    data <- data[,c("index","name","value","std.dev","CV",paste(data$index))]
    data$name <- as.character(data$name)
  if(return_type=="data"){
    out <- data
  }else if(return_type=="all"){
    out <- list("data"=data,"log_det_hessian"=log_det_hessian)
  }
  return(out)
}
