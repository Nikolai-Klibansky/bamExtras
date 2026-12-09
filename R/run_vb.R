#' Fit von Bertalanffy growth model with ADMB
#' @param vb_dat_obj Initial dat file read in as a character vector with readLines(con=dat_file), specific to `run_vb()`. Will be modified by the function with values supplied to other arguments.
#' @param vb_tpl_obj Initial tpl file read in as a character vector with readLines(con=tpl_file), specific to `run_vb()`. Will be modified by the function with values supplied to other arguments.
#' @param data Data frame containing age data with the following columns: 1. age, 2. length, 3. size limit, 4. inverse weighting. The column names can vary, but should appear that order for the function to work properly.
#' @param set_Linf Linf parameter input vector in the following order: 1. initial guess, 2. lower bound, 3. upper bound, 4. phase of estimation
#' @param set_K K parameter input (see Details)
#' @param set_t0 t0 parameter input vector in the following order: 1. initial guess, 2. lower bound, 3. upper bound, 4. phase of estimation
#' @param set_varpar varpar parameter input vector in the following order: 1. initial guess, 2. lower bound, 3. upper bound, 4. phase of estimation
#' @param switch_varpar Switching variable to set the calculation of `varpar`. Possible values include 1, 2, or 3. If 1 estimate \eqn{\sigma} (\eqn{\text{varpar}=\sigma}); if 2, = estimate CV (\eqn{\text{varpar}=\sigma/L_{pred}}); if 3, estimate the ratio of variance to mean (\eqn{\text{varpar}=\sigma^2/L_{pred}})
#' @param alpha Used for calculating confidence bands above and below predicted lengths, assuming normal error distribution. Defines the proportion of a normal distribution above and below a particular quantile. When \eqn{\alpha = 0.05}, 95\\% confidence bands are computed. Note that computation of confidence bands differs dependent upon switch_varpar
#' @param fileName Name given to BAM files, not including file extensions.
#' @param dir_vb Name of directory to write ADMB files to, relative to the working directory.
#' @param admb_options Character string pasted to fileName to build \code{run_command} when running BAM with \code{shell(run_command)}. See \href{https://www.admb-project.org/docs/refcards/admb-additional-reference-card.pdf}{ADMB reference card} for more options.
#' (i.e. \code{run_command <- paste(fileName, admb_options)})
#' @param admb2r_obj Character string containing admb2r C++ code, which is written with \code{base::writeLines} to \code{dir_bam}
#' @param cleanup List object written to \code{cleanup.bat} file in \code{dir_bam}.
#' @param unlink_dir_vb Should \code{dir_vb} be unlinked (deleted) after this function is run?
#' @returns von Bertalanffy growth model parameter estimates
#' @keywords bam stock assessment fisheries
#' @author Nikolai Klibansky
#' @note ADMB growth model code authored by NOAA NMFS Southeast Fisheries Science Center
#' @details Inputs to `set_Linf`, `set_K`, `set_t0`, and `set_varpar` are numeric vectors with values in the following order: 1. initial guess, 2. lower bound, 3. upper bound, 4. phase of estimation. Default values work well for the the gray triggerfish age data. When set to NULL, values of `set_Linf` and `set_varpar` are estimated internally based on length values in `data`.
#' @export
#' @examples
#' \dontrun{
#' }
#'
# fit von bert model
run_vb <- function(vb_dat_obj=vb_dat_GrayTriggerfish,
                   vb_tpl_obj=vb_tpl_GrayTriggerfish,
                   data=NULL,
                   set_Linf=NULL,
                   set_K=c(init=0.5,lower=0.01,upper=0.9,phase=1),
                   set_t0=c(init=-0.50,lower=-10.0,upper=0,phase=1),
                   set_varpar=NULL,
                   switch_varpar=2,
                   alpha = 0.05,
                   fileName="vb",
                   dir_vb=NULL,
                   admb_options = '-nox',
                   admb2r_obj = admb2r.cpp,
                   cleanup = list(del=c("*.r0*","*.p0*","*.b0*","*.log","*.rpt","*.obj",
                                        "*.htp","*.eva","*.bar","*.tds","*.o","tmp_admb",
                                        "variance","*.dep","*.hes","*.tmp")),
                  unlink_dir_vb=TRUE
){
  dir_wd <- getwd()
  message(paste("working directory:",dir_wd))
  if(is.null(dir_vb)){
    dir_vb <- file.path(dir_wd,fileName)
  }

  if(!dir.exists(dir_vb)) {
    dir.create(dir_vb)
    message(paste("Created directory:",dir_vb))
  }
  setwd(dir_vb)

  message(paste("Working directory temporarily changed to:",dir_vb))

  cleanup_bat <- unlist(lapply(1:length(cleanup),function(x){
    xname <- names(cleanup)[x]
    xx <- cleanup[[x]]
    paste(xname,xx)
  }))

  # read ADMB files as a template to modify before fitting
  dat <- vb_dat_obj
  tpl <- vb_tpl_obj
  vb <- bam2r(dat_obj=dat,tpl_obj=tpl,cxx_obj="",is_bam=FALSE)
  init <- vb$init

  # Replace defaults with user supplied values (unless they are NULL)
  if(!is.null(set_Linf)){init$set_Linf <- set_Linf}
  if(!is.null(set_K)){init$set_K <- set_K}
  if(!is.null(set_t0)){init$set_t0 <- set_t0}
  if(!is.null(set_varpar)){init$set_varpar <- set_varpar}
  if(!is.null(switch_varpar)){init$switch_varpar <- switch_varpar}

  if(is.matrix(data)|is.data.frame(data)){
    data <- as.matrix(data)
    init$nobs <- nrow(data)
    init$data <- data
    len_ob <- data[,2]

    # Compute reasonable estimates for Linf
    if(is.null(set_Linf)){
      set_Linf <- c(init=as.numeric(quantile(len_ob,0.95)),
                    lower=as.numeric(quantile(len_ob,0.5)),
                    upper=2*as.numeric(quantile(len_ob,0.95)),
                    phase=1)
      init$set_Linf <- set_Linf
    }
    if(is.null(set_varpar)){
      sd_len_ob <- sd(len_ob,na.rm=TRUE)
      mn_len_ob <- mean(len_ob,na.rm=TRUE)
      cv_len_ob <- sd_len_ob/mn_len_ob
      varcv_len_ob <- sd_len_ob^2/mn_len_ob
      set_varpar <- switch(switch_varpar,
                           "1"=c(init=round(sd_len_ob,4),
                                 lower=round(.1*sd_len_ob,4),
                                 upper=round(2*sd_len_ob,4),
                                 phase=1),
                           "2"=c(init=round(cv_len_ob,4),
                                 lower=round(0.1*cv_len_ob,4),
                                 upper=round(2*cv_len_ob,4),
                                 phase=1),
                           "3"=c(init=round(varcv_len_ob,4),
                                 lower=round(0.1*varcv_len_ob,4),
                                 upper=round(2*varcv_len_ob,4),
                                 phase=1)
      )
      init$set_varpar <- set_varpar
    }

    vb <- bam2r(dat_obj=dat,tpl_obj=tpl,cxx_obj="",init=init,is_bam=FALSE)
    dat <- vb$dat
    tpl <- vb$tpl
    init <- vb$init
  }else{
    dimnames(init$data)[[2]] <- c("age","length","size_lim","inv_wgt")
    warning("run_vb: data not provided. Function run with default vb_dat and vb_tpl.")
  }

  fileName_dat  <- paste0(fileName,".dat")
  fileName_tpl  <- paste0(fileName,".tpl")
  fileName_par  <- paste0(fileName,".par")

  writeLines(text=dat, con=fileName_dat)
  writeLines(text=tpl, con=fileName_tpl)
  writeLines(text=cleanup_bat, con="cleanup.bat")

  compile_command <- paste("admb", fileName)
  message(paste("Compiling",fileName,"model"))
  shell(compile_command)

  #######Run admb
  run_command <- paste(fileName, admb_options)
  message(paste("Running",fileName,"model"))
  shell(run_command)

  par_obj <- readLines(fileName_par)
  n_par <- as.numeric(gsub("^.*# Number of parameters = (.*) Objective.*$","\\1",par_obj[1]))
  lk_total <- as.numeric(gsub("^.*Objective function value = (.*)  Maximum.*$","\\1",par_obj[1]))
  grad_max <- as.numeric(gsub("^.*component = ","\\1",par_obj[1]))
  aic <- 2*n_par + 2*lk_total

  get_cor_out <- get_cor(paste0(fileName,".cor"),return_type = "all")
  write.csv(x=get_cor_out$data,file="vb_results.csv",row.names = FALSE)

  setwd(dir_wd)
  message(paste("Working directory changed back to:",dir_wd))
  if(unlink_dir_vb){
    # delete a directory -- must add recursive = TRUE
    unlink(dir_vb, recursive = TRUE)
  }

  # Configure output
  par_est <- setNames(get_cor_out$data$value,get_cor_out$data$name)
  data_ob <- local({
    a <- init$data
    mode(a) <- "numeric"
    as.data.frame(a)
    })

  age_pr <- seq(min(data_ob[,"age"]),max(data_ob[,"age"]),length=100)
  len_pr <- vb_len(a=age_pr,Linf=par_est[["Linf"]],K=par_est[["K"]],t0=par_est[["t0"]])

  varpar <- par_est[["varpar"]]

  # Vector of predicted sigma values, dependent on switch_varpar
  sigma_pr <- switch(switch_varpar,
                     "1"=rep(varpar,length(len_pr)),
                     "2"=varpar*len_pr,
                     "3"=sqrt(varpar*len_pr)
  )
  quant_CI <- abs(qnorm(alpha/2))
  len_pr_lo <- len_pr - (quant_CI*sigma_pr)
  len_pr_up <- len_pr + (quant_CI*sigma_pr)

  data_pr <- data.frame("age"=age_pr,
                        "len"=len_pr,
                        "len_lo"=len_pr_lo,
                        "len_up"=len_pr_up)


  out <- list(init=init,
           cor=get_cor_out,
           data_ob=data_ob,
           data_pr=data_pr,
           grad_max=grad_max,
           par=par_est,
           n_par=n_par,
           n_obs=init$nobs,
           lk_total=lk_total,
           AIC=aic
                )
  out$results <- as.data.frame(c(out[c("grad_max","n_par","n_obs","lk_total","AIC")],out$par))

  invisible(out)
}
