#' Plot output of ADMB `cor` file

#' Plot output of ADMB `cor` file and create multiple output data frames from output of \code{get_cor}.
#' @param data_cor Output of \code{get_cor} when \code{get_cor(return_type="data")}
#' @param spp bam output `rdat` object from the same model which produced the `cor` file
#' @param dir_fig Path to figures
#' @param graphics_type graphics file types to plot to. Currently, the only option is `pdf` which will save `pdf` files in `dir_fig` with names describing what is plotted in each file. If set to any other value, graphics will just be plotted to the current plotting device.
#' @param plot_groups Names of groups of plots to draw. Possible values include `cor`, `sd`, and `cv`.
#' @returns A list of data frames from the `cor` file. Data frames include correlation matrices for dev and non-dev parameters (`cor_dev` and `cor_nondev`) and slightly modified `data_cor`, with new column `dev_x` which shows the year or age associated with each dev parameter, and `name2`, which is a concatenation of `name` and `dev_x`, giving each parameter a unique name.
#' @details  The function divides the output of the `cor` file into non-dev parameters (e.g. `R0`, `rec_sigma`, `selpar`, `log_avg_F`) and dev parameters (e.g. `dev_Nage`, `dev_F`, `dev_rec`) and treats them separately. Dev parameters are related to the `t.series` element in `spp` in order to identify years or ages (for `dev_Nage`) corresponding to each dev vector. The function then draws two main types of plots. It makes plots of correlation matrices among parameters using \code{\link[corrplot ]{corrplot}}, but does so separately for the non-dev parameters, and then each set of dev parameters. It also plots time series of standard deviations (`std.dev`) or coefficients of variation (`CV`) for each set of dev parameters and plots them against the left y-axis, while plotting the observed dev values against the right y-axis.
#' @keywords bam stock assessment fisheries
#' @author Nikolai Klibansky
#' @export
#' @examples
#' \dontrun{
#' rdat_BlSB <- run_bam("BlackSeaBass",unlink_dir_bam=FALSE)$rdat
#' data_cor <- get_cor(file.path("bam_BlSB","bam.cor"),return_type="data")
#' out <- plot_cor(data_cor,spp=rdat_BlSB)
#' # Take at look at some of the cor file results
#' head(out$data_cor[,1:7])
#' # Focus on the non dev parameters
#' head(out$data_cor[is.na(out$data_cor$dev_x),1:7])
#'
#' # Don't plot pdfs
#' plot_cor(data_cor,spp=rdat_BlSB,graphics_type = "")
#' # Don't plot pdfs and only draw cor plots
#' plot_cor(data_cor,spp=rdat_BlSB,graphics_type = "",plot_groups = "cor")
#' }
#'

plot_cor <- function(data_cor,
                     spp,
                     dir_fig="figs_plot_cor",
                     graphics_type="pdf",
                     plot_groups=c("cor","sd","cv")){
  out <- list()
  plot_groups <- tolower(plot_groups) # make values case-insensitive

  if(!dir.exists(dir_fig)&graphics_type=="pdf") {
    dir.create(dir_fig)
    message(paste("Created directory:",dir_fig))
  }

  # Match dev vectors with useful labels when available (years or ages)
  data_cor$dev_x <- local({
    parname <- as.character(data_cor$name)
    years <- spp$t.series$year

    dev_x <- rep(NA,nrow(data_cor))

    # Assign age to Nage_dev
    dev_x[grepl(pattern="Nage_dev|dev_Nage",x=parname)] <- paste("age",sprintf("%02.0f",spp$a.series$age[-1]),sep="")

    # Assign year to rec_dev (assumes continuous vector of rec_dev)
    years_rec_dev <- with(spp$parm.tvec,{year[min(which(!is.na(log.rec.dev))):max(which(!is.na(log.rec.dev)))]})
    dev_x[grepl(pattern="rec_dev|dev_rec",x=parname)] <- paste(years_rec_dev)

    # Assign year to F_dev vectors
    F_dev_names <- unique(parname[grepl(pattern="log_F_dev_|log_dev_F_",x=parname)])
    t_series <- spp$t.series
    ts_names <- names(t_series)
    for(i in F_dev_names){
      root_i <- gsub(pattern="log_F_dev_|log_dev_F_",replacement = "",x=i)
      if(!grepl(pattern="D_",x=root_i)){
        match_spp_i <- paste("L",gsub(pattern="L_",replacement="",x=root_i),"ob",sep=".")
        name_ts_i <- ts_names[grepl(pattern=match_spp_i,x=ts_names)]
      }
      if(grepl(pattern="D_",x=root_i)){
        match_spp_i <- paste("D",gsub(pattern="D_",replacement="",x=root_i),"ob",sep=".")
        name_ts_i <- ts_names[grepl(pattern=match_spp_i,x=ts_names)]
      }
      years_i <- years[min(which(t_series[,name_ts_i]!=0)):max(which(t_series[,name_ts_i]!=0))]
      dev_x[grepl(pattern=i,x=parname)] <- paste(years_i)
    }

    # Assign year to q_RW_dev vectors
    q_RW_dev_names <- unique(parname[grepl(pattern="q_RW_log_dev_",x=parname)])
    # t_series <- spp$t.series
    # ts_names <- names(t_series)
    for(i in q_RW_dev_names){
      root_i <- gsub(pattern="q_RW_log_dev_",replacement = "",x=i)
      if(!grepl(pattern="U_",x=root_i)){
        match_spp_i <- paste("U",gsub(pattern="U_",replacement="",x=root_i),"ob",sep=".")
        name_ts_i <- ts_names[grepl(pattern=match_spp_i,x=ts_names)]
      }
      years_i <- years[min(which(!is.na(t_series[,name_ts_i]))):(max(which(!is.na(t_series[,name_ts_i])))-1)]
      dev_x[grepl(pattern=i,x=parname)] <- paste(years_i)
    }


    dev_x
  })

  data_cor$name2 <- local({
    a <- data_cor
    par_name <- a$name
    dev_x <- a$dev_x
    par_id <- par_name
    par_id[!is.na(dev_x)] <- paste(par_name[!is.na(dev_x)],dev_x[!is.na(dev_x)],sep="_")
    par_id
  })


  data_cor_rec_dev <- local({
    parname <- as.character(data_cor$name)
    a <- data_cor[grepl(pattern="rec_dev|dev_rec",x=parname),c("index","name","value","std.dev","CV")]
    if(nrow(a)>0){
      rownames(a) <- with(spp$parm.tvec,{year[min(which(!is.na(log.rec.dev))):max(which(!is.na(log.rec.dev)))]})
    }
    a
  })

  M_bam_cor <- local({
    a <- data_cor
    par_name2 <- a$name2
    par_index <- a$index
    b <- as.matrix(a[,paste(par_index)]) # Select only columns with correlation values

    dimnames(b) <- list(par_name2,par_name2)
    b
  })

  M_bam_cor_dev <- M_bam_cor[grepl(pattern="dev",x=rownames(M_bam_cor)),grepl(pattern="dev",x=colnames(M_bam_cor))]
  M_bam_cor_nondev <- M_bam_cor[!grepl(pattern="dev",x=rownames(M_bam_cor)),!grepl(pattern="dev",x=colnames(M_bam_cor))]

  out$cor_dev <- M_bam_cor_dev
  out$cor_nondev <- M_bam_cor_nondev

  dev_types <- unique(data_cor$name[grepl(pattern="dev",x=data_cor$name)])
  for(dev_type_i in dev_types){
    M_out <-   M_bam_cor[grepl(pattern=dev_type_i,x=rownames(M_bam_cor)),grepl(pattern=dev_type_i,x=colnames(M_bam_cor))]
    rownames(M_out) <- gsub(pattern=paste(dev_type_i,".",sep=""),replacement="",x=rownames(M_out))
    colnames(M_out) <- gsub(pattern=paste(dev_type_i,".",sep=""),replacement="",x=colnames(M_out))
    assign(x=paste("M_bam_cor",dev_type_i,sep="_"),value=M_out)
  }

  data_cor_sub <- data_cor[,c("name2","value")]
  data_cor_sub$name2 <- gsub(pattern="_",replacement=".",x=data_cor_sub$name2)

  out$cor_dev <- M_bam_cor_dev
  out$cor_nondev <- M_bam_cor_nondev

  # Rearrange columns
  out$data_cor <- local({
    a <- data_cor
    b <- a[,!names(a)%in%c("dev_x","name2")]
    name_ix <- which(names(b)=="name")
    c <- b[,1:name_ix]
    d <- a[,c("name2","dev_x")]
    e <- b[,(name_ix+1):ncol(b)]
    cbind(c,d,e)
  })

  ### cor plots
  if("cor"%in%plot_groups){
    if(graphics_type=="pdf"){pdf(file.path(dir_fig,"cor_par_nondev.pdf"),width=12,height=13)}
    par(oma=c(0,0,0,0),mgp=c(1,.2,0),cex.lab=0.75,cex.axis=1,cex=1,tck=-0.01,xpd=TRUE)
    corrplot::corrplot(M_bam_cor_nondev,method="circle",type="lower",
             mar=c(0,0,2,0),main="correlations among parameters, excluding devs")
    if(graphics_type=="pdf"){on.exit(dev.off())}

    M_bam_cor_dev_names <- paste("M_bam_cor",dev_types,sep="_")
    for(M_name_i in M_bam_cor_dev_names){
      M_i <- get(M_name_i)

      pdf_name_i <- gsub(pattern="M_bam_cor_",replacement="cor_",M_name_i)
      if(graphics_type=="pdf"){pdf(file.path(dir_fig,paste(pdf_name_i,"pdf",sep=".")),width=10,height=11)}
      par(oma=c(0,0,0,0),mgp=c(1,.2,0),cex.lab=0.75,cex.axis=1,cex=1,tck=-0.01,xpd=TRUE)
      corrplot::corrplot(M_i,method="circle",type="lower",
               mar=c(0,0,2,0),main=pdf_name_i)
      if(graphics_type=="pdf"){on.exit(dev.off())}
    }
  }

  ### std.dev plots
  if("sd"%in%plot_groups){
    M_i <- M_bam_cor_nondev
    var_names <- rownames(M_i)
    std.dev <- data_cor[data_cor$name2%in%var_names,"std.dev"]
    value <- data_cor[data_cor$name2%in%var_names,"value"]
    x <- 1:length(std.dev)
    if(graphics_type=="pdf"){pdf(file.path(dir_fig,"sd_par_nondev.pdf"),width=6,height=6)}
    par(mfrow=c(1,1),mar=c(10,3,2,2),oma=c(0,0,0,0),mgp=c(1,.2,0),cex.lab=1,cex.axis=0.5,cex=1,tck=-0.005,lend="butt")
    plot(x=x,y=std.dev,ylab="std.dev",main="non-dev parameters",col="black",type="h",lwd=5,
         xaxt="n",xlab="")
    axis(side=1,at=x,labels=var_names,las=2)
    grid()
    par(new=TRUE)
    plot(x=x,value,type="p",pch=16,col="red",
         xaxt="n",yaxt="n",xlab="",ylab="")
    axis(side=4,at=pretty(value),col="red",col.axis="red")
    mtext(text="value",side = 4,line=par("mgp")[1],col="red")
    if(graphics_type=="pdf"){on.exit(dev.off())}

    M_bam_cor_dev_names <- paste("M_bam_cor",dev_types,sep="_")
    for(M_name_i in M_bam_cor_dev_names){
      M_name_root_i <- gsub(pattern="M_bam_cor_",replacement = "",x=M_name_i)
      M_i <- get(M_name_i)
      var_names <- rownames(M_i)
      name2 <- paste(M_name_root_i,var_names,sep="_")
      std.dev <- data_cor[data_cor$name2%in%name2,"std.dev"]
      value <- data_cor[data_cor$name2%in%name2,"value"]
      bar_label <- data_cor[data_cor$name2%in%name2,"dev_x"]
      x <- 1:length(std.dev)
      if(graphics_type=="pdf"){pdf(file.path(dir_fig,paste0("sd_",M_name_root_i,".pdf")),width=8,height=8)}
      par(mfrow=c(1,1),mar=c(5,3,2,2),oma=c(0,0,0,0),mgp=c(1,.2,0),cex.lab=1,cex.axis=1,cex=1,tck=-0.005,lend="butt")
      plot(x=x,y=std.dev,ylab="std.dev",main=M_name_root_i,col="black",type="h",lwd=5,
           xaxt="n",xlab="")
      axis(side=1,at=x,labels=bar_label,las=2)
      grid()
      par(new=TRUE)
      plot(x=x,value,type="o",pch=16,col="red",
           xaxt="n",yaxt="n",xlab="",ylab="")
      axis(side=4,at=pretty(value),col="red",col.axis="red")
      mtext(text="value",side = 4,line=par("mgp")[1],col="red")
      if(graphics_type=="pdf"){on.exit(dev.off())}
    }
  }

  ### cv plots
  if("cv"%in%plot_groups){
    M_i <- M_bam_cor_nondev
    var_names <- rownames(M_i)
    CV <- data_cor[data_cor$name2%in%var_names,"CV"]
    value <- data_cor[data_cor$name2%in%var_names,"value"]
    x <- 1:length(CV)
    if(graphics_type=="pdf"){pdf(file.path(dir_fig,"cv_par_nondev.pdf"),width=6,height=6)}
    par(mfrow=c(1,1),mar=c(10,3,2,2),oma=c(0,0,0,0),mgp=c(1,.2,0),cex.lab=1,cex.axis=0.5,cex=1,tck=-0.005,lend="butt")
    plot(x=x,y=CV,ylab="CV",main="non-dev parameters",col="black",type="h",lwd=5,
         xaxt="n",xlab="")
    axis(side=1,at=x,labels=var_names,las=2)
    grid()
    par(new=TRUE)
    plot(x=x,value,type="p",pch=16,col="red",
         xaxt="n",yaxt="n",xlab="",ylab="")
    axis(side=4,at=pretty(value),col="red",col.axis="red")
    mtext(text="value",side = 4,line=par("mgp")[1],col="red")
    if(graphics_type=="pdf"){on.exit(dev.off())}

    M_bam_cor_dev_names <- paste("M_bam_cor",dev_types,sep="_")
    for(M_name_i in M_bam_cor_dev_names){
      M_name_root_i <- gsub(pattern="M_bam_cor_",replacement = "",x=M_name_i)
      M_i <- get(M_name_i)
      var_names <- rownames(M_i)
      name2 <- paste(M_name_root_i,var_names,sep="_")
      CV <- data_cor[data_cor$name2%in%name2,"CV"]
      value <- data_cor[data_cor$name2%in%name2,"value"]
      bar_label <- data_cor[data_cor$name2%in%name2,"dev_x"]
      x <- 1:length(CV)
      if(graphics_type=="pdf"){pdf(file.path(dir_fig,paste0("cv_",M_name_root_i,".pdf")),width=8,height=8)}
      par(mfrow=c(1,1),mar=c(5,3,2,2),oma=c(0,0,0,0),mgp=c(1,.2,0),cex.lab=1,cex.axis=1,cex=1,tck=-0.005,lend="butt")
      plot(x=x,y=CV,ylab="CV",main=M_name_root_i,col="black",type="h",lwd=5,
           xaxt="n",xlab="")
      axis(side=1,at=x,labels=bar_label,las=2)
      grid()
      par(new=TRUE)
      plot(x=x,value,type="o",pch=16,col="red",
           xaxt="n",yaxt="n",xlab="",ylab="")
      axis(side=4,at=pretty(value),col="red",col.axis="red")
      mtext(text="value",side = 4,line=par("mgp")[1],col="red")
      if(graphics_type=="pdf"){on.exit(dev.off())}
    }
  }

  invisible(out)
  }
