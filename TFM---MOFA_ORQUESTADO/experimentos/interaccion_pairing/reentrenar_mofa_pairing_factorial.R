#!/usr/bin/env Rscript
# =============================================================================
# TOMATES | EXPERIMENTO FACTORIAL DE REENTRENAMIENTO MOFA2
# Pregunta: ¿interaccion Condition:Duration en F2/F3 se pierde por la seleccion de
# VOC, por la seleccion RNA, o por la disponibilidad RNA (PairingType)?
#
# Necesita: Rscript, MOFA2, DESeq2, cluster. Recomendada: digest.
# Uso:
#   Rscript reentrenar_mofa_pairing_factorial.R \
#     /ruta/CHRISTIAN/RNA_df_filter.csv \
#     /ruta/CHRISTIAN/volatilomas_norm2.csv \
#     /ruta/INTERACCION_TOMATES \
#     /ruta/salida
# O bien RNA_VST_RDS=/ruta/rna_vst.rds para reutilizar VST EXACTO del pipeline.
# Controles: MOFA_K_GRID=5,10 MOFA_N_SEEDS=10 MOFA_MAXITER=1500
# IMPORTANTE: modelos/seleccion de caracteristicas ya derivados de estas muestras
# => COMPARACION IN-SAMPLE, no es validacion predictiva.
# =============================================================================

args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
  stop("Uso: Rscript reentrenar_mofa_pairing_factorial.R RNA_df_filter.csv volatilomas_norm2.csv INTERACCION_TOMATES/ SALIDA/")
}
RNA_COUNTS_FILE <- normalizePath(args[1],mustWork=TRUE)
VOC_FILE <- normalizePath(args[2],mustWork=TRUE)
PACKAGE_DIR <- normalizePath(args[3],mustWork=TRUE)
OUT_DIR <- normalizePath(args[4],mustWork=FALSE)
dir.create(OUT_DIR,recursive=TRUE,showWarnings=FALSE)
for (pkg in c("MOFA2","DESeq2","cluster")) {
  if (!requireNamespace(pkg,quietly=TRUE)) stop("Instala el paquete R: ",pkg)
}
K_GRID <- as.integer(strsplit(Sys.getenv("MOFA_K_GRID","5"),",",fixed=TRUE)[[1]])
N_SEEDS <- as.integer(Sys.getenv("MOFA_N_SEEDS","5"))
MAXITER <- as.integer(Sys.getenv("MOFA_MAXITER","1500"))
SEEDS <- seq_len(N_SEEDS)
stopifnot(length(K_GRID)>0, all(is.finite(K_GRID)), all(K_GRID>1L),N_SEEDS>0L,MAXITER>0L)

read_mat <- function(path) {
  x <- as.matrix(read.csv(path,row.names=1,check.names=FALSE))
  storage.mode(x) <- "double"
  stopifnot(!is.null(rownames(x)),!is.null(colnames(x)), !anyDuplicated(rownames(x)),
            !anyDuplicated(colnames(x)),!any(is.infinite(x)))
  x
}
meta <- read.csv(file.path(PACKAGE_DIR,"sample_metadata_usada.csv"),stringsAsFactors=FALSE)
stopifnot(all(c("sample","Condition","Duration","PairingType")%in%names(meta)))
stopifnot(!anyDuplicated(meta$sample))
meta$Condition <- factor(meta$Condition,levels=c("MOCK","AVIR","VIR"))
meta$Duration <- factor(meta$Duration,levels=c("0_days","2_days","5_days","10_days"))
meta$PairingType <- factor(meta$PairingType,levels=c("Unpaired","Paired"))
meta$PairingIndicator <- as.integer(meta$PairingType=="Paired")
meta$Group <- interaction(meta$Condition,meta$Duration,sep="_",drop=TRUE)
stopifnot(!anyNA(meta[,c("Condition","Duration","PairingType")]))
all_samples <- as.character(meta$sample)

vol_mat <- read_mat(VOC_FILE)
stopifnot(setequal(all_samples,colnames(vol_mat)))
vol_mat <- vol_mat[,all_samples,drop=FALSE]

rna_vst_source <- Sys.getenv("RNA_VST_RDS","")
cache <- file.path(OUT_DIR,"rna_vst_reconstruido.rds")
cache_stamp <- paste0(cache, ".source_md5")
counts_md5 <- unname(tools::md5sum(RNA_COUNTS_FILE))
if (nzchar(rna_vst_source)) {
  rna_vst_source <- normalizePath(rna_vst_source,mustWork=TRUE)
  rna_vst <- as.matrix(readRDS(rna_vst_source))
  cat("[RNA] VST cargado del RDS existente:",rna_vst_source,"\n")
} else if (file.exists(cache) && file.exists(cache_stamp) &&
           identical(readLines(cache_stamp,warn=FALSE),counts_md5)) {
  rna_vst <- readRDS(cache)
  cat("[RNA] VST reconstruido recuperado desde cache.\n")
} else {
  cat("[RNA] Reconstruyendo VST desde RNA_df_filter.csv con DESeq2.\n")
  rnac <- read_mat(RNA_COUNTS_FILE)
  paired <- as.character(meta$sample[meta$PairingType=="Paired"])
  stopifnot(setequal(colnames(rnac),paired))
  rnac <- rnac[,paired,drop=FALSE]
  stopifnot(all(is.finite(rnac)),all(rnac>=0),all(abs(rnac-round(rnac))<1e-7))
  cd <- meta[match(paired,meta$sample),,drop=FALSE]
  rownames(cd) <- paired
  counts <- round(rnac)
  storage.mode(counts) <- "integer"
  dds <- DESeq2::DESeqDataSetFromMatrix(countData=counts,colData=cd,
                                         design=~ Condition*Duration)
  # Replica la familia de pasos del script de preprocesamiento adjunto.
  dds <- DESeq2::DESeq(dds,test="LRT",reduced=~Condition+Duration,quiet=TRUE)
  rna_vst <- SummarizedExperiment::assay(DESeq2::vst(dds,blind=FALSE))
  saveRDS(rna_vst,cache)
  writeLines(counts_md5,cache_stamp)
  cat("[RNA] VST guardado en cache.\n")
}
stopifnot(!is.null(rownames(rna_vst)),!is.null(colnames(rna_vst)),
          !anyDuplicated(rownames(rna_vst)),!anyDuplicated(colnames(rna_vst)))
paired <- as.character(meta$sample[meta$PairingType=="Paired"])
stopifnot(setequal(colnames(rna_vst),paired))
rna_vst <- rna_vst[,paired,drop=FALSE]

# Firma de entradas/preprocesamiento para una reanudacion segura.
# Incluye los contenidos (no las rutas) y la version del propio script.
script_arg <- grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
script_path <- if(length(script_arg)) sub("^--file=","",script_arg[1]) else ""
script_md5 <- if(nzchar(script_path) && file.exists(script_path))
  unname(tools::md5sum(script_path)) else "DESCONOCIDO"
input_paths <- c(RNA_COUNTS_FILE,VOC_FILE,file.path(PACKAGE_DIR,"sample_metadata_usada.csv"),
  list.files(PACKAGE_DIR,pattern="^features_.*\\.csv$",full.names=TRUE))
if(nzchar(rna_vst_source)) input_paths <- c(input_paths,rna_vst_source)
else input_paths <- c(input_paths,cache)
input_md5 <- unname(tools::md5sum(input_paths))
input_md5 <- paste(input_md5,collapse="|")
run_signature <- paste(input_md5,script_md5,as.character(packageVersion("MOFA2")),
                       MAXITER,"medium",0.02,"scale_views=TRUE",sep="|")
writeLines(c(paste("MD5 inputs:",input_md5),paste("MD5 script:",script_md5),
             paste("MOFA2:",as.character(packageVersion("MOFA2"))),
             paste("MAXITER:",MAXITER)),file.path(OUT_DIR,"00_procedencia_entrada.txt"))

# ---- Correccion parcial VOC: mantenemos Condition * Duration ------------
# La matriz incluye intercepto, efectos biologicos e indicador de RNA presente.
# Para VOC con NA se estima con las observaciones disponibles.
# Si el patron no identifica gamma se deja ese VOC SIN corregir y se registra.
X <- stats::model.matrix(~ Condition*Duration + PairingIndicator,data=meta)
tech_idx <- match("PairingIndicator",colnames(X))
stopifnot(!is.na(tech_idx),qr(X)$rank==ncol(X))
vol_corrected <- vol_mat
correction_report <- data.frame(VOC=rownames(vol_mat),N_nonmissing=NA_integer_,
     Gamma=NA_real_,Corrected=FALSE,Reason=NA_character_,stringsAsFactors=FALSE)
for (i in seq_len(nrow(vol_mat))) {
  yi <- as.numeric(vol_mat[i,]);ok <- is.finite(yi)
  correction_report$N_nonmissing[i] <- sum(ok)
  if(sum(ok)<=ncol(X)+2L || qr(X[ok,,drop=FALSE])$rank<ncol(X)) {
    correction_report$Reason[i] <- "No estimable por datos faltantes/rango"
    next
  }
  coefi <- stats::lm.fit(X[ok,,drop=FALSE],yi[ok])$coefficients
  gamma <- as.numeric(coefi[tech_idx])
  if(!is.finite(gamma)) {
    correction_report$Reason[i] <- "Gamma no finito"
    next
  }
  # Unpaired como referencia tecnica. Mantiene NA en sus posiciones originales.
  vol_corrected[i,ok] <- yi[ok] - gamma*meta$PairingIndicator[ok]
  correction_report$Gamma[i] <- gamma
  correction_report$Corrected[i] <- TRUE
  correction_report$Reason[i] <- "OK"
}
write.csv(correction_report,file.path(OUT_DIR,"00_coeficientes_pairing_VOC.csv"),row.names=FALSE)
cat("[VOC] corregidos",sum(correction_report$Corrected),"de",nrow(vol_mat),"\n")

get_features <- function(scenario,view) {
  p <- file.path(PACKAGE_DIR,sprintf("features_%s_%s.csv",scenario,view))
  f <- as.character(read.csv(p,stringsAsFactors=FALSE)$feature)
  stopifnot(length(f)>0,!anyDuplicated(f))
  f
}
feature_scenarios <- expand.grid(RNA=c("Original","Multiobjetivo"),
                                 VOC=c("Original","Multiobjetivo"),
                                 stringsAsFactors=FALSE)
if (length(intersect(get_features("Original","Volatilome"),
                     get_features("Multiobjetivo","Volatilome")))==0L) stop("No hay solapamiento VOC")

align_rna <- function(features,samples) {
  z <- matrix(NA_real_,nrow=length(features),ncol=length(samples),
              dimnames=list(features,samples))
  ix <- intersect(samples,colnames(rna_vst))
  z[,ix] <- rna_vst[features,ix,drop=FALSE]
  z
}

extract_Z <- function(m) {
  z <- MOFA2::get_factors(m,factors="all",scale=FALSE,as.data.frame=FALSE)
  if(is.list(z)) z <- do.call(rbind,z)
  as.matrix(z)
}
ss_residual <- function(Y,X) {
  sum(qr.resid(qr(X),Y)^2)
}
metrics_Z <- function(Z,md) {
  if(nrow(Z)<20L)return(NULL)
  md <- md[match(rownames(Z),md$sample),,drop=FALSE]
  stopifnot(!anyNA(md$sample))
  keep <- vapply(seq_len(ncol(Z)),function(j) all(is.finite(Z[,j]))&&sd(Z[,j])>1e-10,logical(1))
  Z <- Z[,keep,drop=FALSE]
  if(!ncol(Z)) return(NULL)
  Z <- scale(Z)
  x0 <- matrix(1,nrow(Z),1);sst<-ss_residual(Z,x0)
  Xmain <- model.matrix(~Condition+Duration,data=md)
  Xfull <- model.matrix(~Condition*Duration,data=md)
  if(qr(Xfull)$rank<ncol(Xfull) || nrow(Z)-qr(Xfull)$rank<2)return(NULL)
  inter <- (ss_residual(Z,Xmain)-ss_residual(Z,Xfull))/sst
  if(length(unique(md$PairingType))>1) {
    Xpair <- model.matrix(~PairingType,data=md)
    Xfull_pair <- model.matrix(~PairingType+Condition*Duration,data=md)
    Xmain_pair <- model.matrix(~PairingType+Condition+Duration,data=md)
    Xpairlast <- model.matrix(~Condition*Duration+PairingType,data=md)
    inter <- (ss_residual(Z,Xmain_pair)-ss_residual(Z,Xfull_pair))/sst
    bio <- (ss_residual(Z,Xpair)-ss_residual(Z,Xfull_pair))/sst
    tech <- (ss_residual(Z,Xfull)-ss_residual(Z,Xpairlast))/sst
  } else {
    bio <- (sst-ss_residual(Z,Xfull))/sst; tech <- NA_real_
  }
  paircorr <- if(ncol(Z)>1L) abs(cor(Z)) else matrix(0,1,1)
  maxcor <- if(ncol(Z)>1L) max(paircorr[upper.tri(paircorr)]) else 0
  get_sil <- function(label) {
    ff <- droplevels(factor(label));ns <- table(ff)
    if(length(ns)<2L || any(ns<2L))return(NA_real_)
    mean(cluster::silhouette(as.integer(ff),stats::dist(Z))[,"sil_width"])
  }
  sil_group <- get_sil(md$Group)
  sil_cond <- get_sil(md$Condition)
  sil_time <- get_sil(md$Duration)
  sil_cond_by_day <- tapply(seq_len(nrow(md)),md$Duration,function(ix){
    if(length(ix)<6L || any(table(md$Condition[ix])<2L))return(NA_real_)
    mean(cluster::silhouette(as.integer(droplevels(md$Condition[ix])),stats::dist(Z[ix,,drop=FALSE]))[,"sil_width"])
  })
  list(N=nrow(Z),K_Active=ncol(Z),R2_Bio=as.numeric(bio),
       R2_Interaction=as.numeric(inter),R2_Pairing_ajustado=as.numeric(tech),
       Sil_Condition=sil_cond,Sil_Duration=sil_time,Sil_Group=sil_group,
       Sil_Cond_D0=as.numeric(sil_cond_by_day[["0_days"]]),
       Sil_Cond_D2=as.numeric(sil_cond_by_day[["2_days"]]),
       Sil_Cond_D5=as.numeric(sil_cond_by_day[["5_days"]]),
       Sil_Cond_D10=as.numeric(sil_cond_by_day[["10_days"]]),
       MaxAbsCorr=maxcor)
}

# ---- Entrenamiento factorial: 2 RNA x 2 VOC x RAW/CORR x K x semillas ----
# Puntos de control: NO se borran los modelos de otras semillas/configuraciones.
summary_path <- file.path(OUT_DIR,"01_resumen_entrenamientos.csv")
res <- if(file.exists(summary_path))read.csv(summary_path,stringsAsFactors=FALSE) else data.frame()
for(j in seq_len(nrow(feature_scenarios))) {
  rn <- feature_scenarios$RNA[j]
  vv <- feature_scenarios$VOC[j]
  fr <- get_features(rn,"RNAseq")
  fv <- get_features(vv,"Volatilome")
  stopifnot(all(fr%in%rownames(rna_vst)),all(fv%in%rownames(vol_mat)))
  rna <- align_rna(fr,all_samples)
  for(correction in c("RAW","CORR")) {
    chosen_vol <- if(correction=="CORR")vol_corrected else vol_mat
    voc <- chosen_vol[fv,all_samples,drop=FALSE]
    for(K in K_GRID) for(seed in SEEDS) {
      key <- sprintf("RNA_%s_VOC_%s_%s_K%02d_seed%02d",rn,vv,correction,K,seed)
      file <- file.path(OUT_DIR,paste0(key,".hdf5"))
      stamp <- paste0(file,".ok")
      stamp_value <- paste(run_signature,key,sep="|")
      cat("[MOFA]",key,"\n")
      ans <- tryCatch({
        if(file.exists(file) && file.exists(stamp) &&
           identical(readLines(stamp,warn=FALSE),stamp_value)) {
          m <- MOFA2::load_model(file)
        } else {
          if(file.exists(file)) {
            warning("HDF5 sin firma valida o parametros cambiados: se reentrena ",file)
            unlink(file)
          }
          if(file.exists(stamp))unlink(stamp)
          o <- MOFA2::create_mofa(list(RNAseq=rna,Volatilome=voc))
          sm <- MOFA2::samples_metadata(o)
          md <- meta[match(sm$sample,meta$sample),,drop=FALSE]
          md$group <- sm$group
          md <- md[,c("sample","group",setdiff(names(md),c("sample","group"))),drop=FALSE]
          MOFA2::samples_metadata(o) <- md
          dopt <- MOFA2::get_default_data_options(o);dopt$scale_views <- TRUE
          mopt <- MOFA2::get_default_model_options(o);mopt$num_factors <- K
          topt <- MOFA2::get_default_training_options(o)
          topt$seed <- seed;topt$maxiter <- MAXITER
          topt$convergence_mode <- "medium";topt$drop_factor_threshold <- .02
          topt$verbose <- FALSE
          prep <- MOFA2::prepare_mofa(o,data_options=dopt,model_options=mopt,training_options=topt)
          m <- MOFA2::run_mofa(prep,outfile=file,use_basilisk=TRUE,save_data=FALSE)
          writeLines(stamp_value,stamp)
        }
        z <- extract_Z(m)
        stopifnot(setequal(rownames(z),all_samples))
        mets <- metrics_Z(z,meta)
        stopifnot(!is.null(mets))
        pp <- as.character(meta$sample[meta$PairingType=="Paired"])
        uu <- as.character(meta$sample[meta$PairingType=="Unpaired"])
        ep <- metrics_Z(z[pp,,drop=FALSE],meta)
        eu <- metrics_Z(z[uu,,drop=FALSE],meta)
        if(!is.null(ep)) mets$R2_Interaction_Paired <- ep$R2_Interaction
        if(!is.null(eu)) mets$R2_Interaction_Unpaired <- eu$R2_Interaction
        rr <- MOFA2::get_variance_explained(m)$r2_total[[1]]
        mets$R2_Vista_RNA <- as.numeric(rr["RNAseq"])
        mets$R2_Vista_VOC <- as.numeric(rr["Volatilome"])
        write.csv(data.frame(sample=rownames(z),z,check.names=FALSE),
                  file.path(OUT_DIR,paste0(key,"_factors.csv")),row.names=FALSE)
        as.data.frame(c(list(RNA_Selection=rn,VOC_Selection=vv,Correction=correction,
             K_Initial=K,Seed=seed,File=file,Status="OK",Error=""),mets),
             stringsAsFactors=FALSE,check.names=FALSE)
      },error=function(e) {
        warning("ERROR en ",key,": ",conditionMessage(e))
        data.frame(RNA_Selection=rn,VOC_Selection=vv,Correction=correction,
          K_Initial=K,Seed=seed,File=file,Status="ERROR",Error=conditionMessage(e),
          stringsAsFactors=FALSE)
      })
      if(nrow(res)) {
        # Si se reejecuta, la ultima lectura valida sustituye la fila vieja.
        keeprow <- !(res$RNA_Selection==rn & res$VOC_Selection==vv &
            res$Correction==correction & res$K_Initial==K & res$Seed==seed)
        res <- res[keeprow,,drop=FALSE]
      }
      # rbind con relleno de columnas para tolerar filas de error.
      if (nrow(res)==0L) {
        res <- ans
      } else {
        allcols <- union(names(res),names(ans))
        for(nm in setdiff(allcols,names(res))) res[[nm]] <- rep(NA,nrow(res))
        for(nm in setdiff(allcols,names(ans))) ans[[nm]] <- rep(NA,nrow(ans))
        res <- rbind(res[,allcols,drop=FALSE],ans[,allcols,drop=FALSE])
      }
      write.csv(res,summary_path,row.names=FALSE)
      rm(ans);gc(verbose=FALSE)
    }
  }
}
cat("FINALIZADO. Analiza",summary_path,"sin seleccionar solo por R2.\n")
