#{
#require(lattice)
#require(dplyr)
#require(stringr)

#require(clanTools)
#require(clanLattice)
#require(clanDevice)

# Script : clanMP3 (package for github)
# Created: August 7, 2026
# Revised: August 9, 2026
# Name   : Claus E. Andersen (clan@dtu.dk)

# Objective: Demonstration of R package clanMP3 to analyse
# depth-dose curves in megavoltage electron beams obtained
# with the MP3 water phantom system from PTW in Germany.
# See demo function (clanMP3.electron.demo) for further details.


#########################################
#' TRS398.R50.from.R50.ion.g.cm2
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export TRS398.R50.from.R50.ion.g.cm2
TRS398.R50.from.R50.ion.g.cm2 <- function(R50.ion.g.cm2 = 32){
# All in units of g/cm2
R50 <- 1.059 * R50.ion.g.cm2 - 0.370
if(R50.ion.g.cm2  < 10){
  R50 <- 1.029 * R50.ion.g.cm2 - 0.060
}
return(R50)
}


#' TRS398.SPR.Burns
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export TRS398.SPR.Burns
########################################
TRS398.SPR.Burns <- function(R50.g.cm2=4,z.g.cm2=1){
# R50 and z in units of g/cm2!!
# Restricted stopping power ratio: Water/air delta = 10 keV
# To convert and ionization current (I) to dose (D)
# use D = I * SPR

A <- 1.0752
B <- -0.50867
C <- 0.088670
D <- -0.08402

E <- -0.42806
F <- 0.064627
G <- 0.003085
H <- -0.12460

TT <- A + B*log(R50.g.cm2) + C*(log(R50.g.cm2))^2 + D*z.g.cm2/R50.g.cm2
NN <- 1 + E*log(R50.g.cm2) + F*(log(R50.g.cm2))^2 + G * (log(R50.g.cm2))^3 + H*(z.g.cm2/R50.g.cm2)
SPR <- TT/NN
return(SPR)
}

########################################
#' TRS398.get.df.TVM.coeff
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export TRS398.get.df.TVM.coeff
TRS398.get.df.TVM.coeff <- function(x=NULL){
# TRS-398: Two-voltage recombination correction
df.TVM.coeff <-rbind(
data.frame(HV.ratio=2,  a0=2.337,a1=-3.636,a2=2.299),
data.frame(HV.ratio=2.5,a0=1.474,a1=-1.587,a2=1.114),
data.frame(HV.ratio=3,  a0=1.198,a1=-0.875,a2=0.677),
data.frame(HV.ratio=3.5,a0=1.080,a1=-0.542,a2=0.463),
data.frame(HV.ratio=4,  a0=1.022,a1=-0.363,a2=0.341),
data.frame(HV.ratio=5,  a0=0.975,a1=-0.188,a2=0.214)
)
return(df.TVM.coeff )
}

########################################
#' panel.electron.beam.analysis
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export panel.electron.beam.analysis
panel.electron.beam.analysis <- function(x,y,...,
fm.inv=fm.inv,peak.fit.results=peak.fit.results,
mm.R50.ion=mm.R50.ion,g.cm2.R50=g.cm2.R50,mm.zref=mm.zref,
g.cm3.rho.water=g.cm3.rho.water,
do.polarity.correction=do.polarity.correction,
do.recombination.correction=do.recombination.correction,
plt.param=plt.param,df.meta.group.sel=df.meta.group.sel){
panel.xyplot(x,y,...)
panel.abline(fm.inv,col="red",lwd=2)

panel.points(peak.fit.results$df.fitted$x,peak.fit.results$df.fitted$y/peak.fit.results$y.peak,col="red",pch=16,cex=0.4)

panel.abline(h=0,lty="dashed")
panel.abline(v=0,lty="dashed")
panel.abline(h=1,lty="dashed")
panel.abline(h=0.5,lty="dashed")
panel.abline(v=peak.fit.results$x.peak,lty="dashed")
panel.abline(v=mm.R50.ion,lty="dashed")
panel.abline(v=mm.zref,lty="dashed",col="lightblue",lwd=2)
cex0 <- plt.param$cex.txt

# Bremsstahlung tail
ok <- x > mm.R50.ion + 30
xx <- x[ok]
yy <- y[ok]
fm.brems <- lm(yy~xx)
panel.abline(fm.brems,lty="solid",col="pink",lwd=2)
brems.at.surface <- predict(fm.brems,newdata=data.frame(xx=0))

x0 <- plt.param$x0.txt
y0 <- plt.param$y0.txt
dy0 <- plt.param$dy0.txt

grid::grid.text(paste("gid =", df.meta.group.sel$gid),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0

grid::grid.text(paste("Scan(s) =", clanTools::string.begin.end(df.meta.group.sel$flist,20,plt.param$nmax.txt)),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0

grid::grid.text(paste("Note =", clanTools::string.begin.end(df.meta.group.sel$note,20,plt.param$nmax.txt)),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = max(0.0,cex0)))
y0 <- y0 - dy0



if(df.meta.group.sel$alg %in% c("ic4","ic.avg")){
grid::grid.text(paste("R50.ion =", sprintf("%.3f",mm.R50.ion),"mm"),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0
}

if(df.meta.group.sel$alg %in% c("ssd.avg")){
grid::grid.text(paste("R50 (in mm) =", sprintf("%.3f",mm.R50.ion),"mm"),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0
}


grid::grid.text(paste("R50 =", sprintf("%.3f",g.cm2.R50),"g/cm2"),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0


grid::grid.text(paste("zref =", sprintf("%.3f",mm.zref),"mm"),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0


grid::grid.text(paste("zmax =", sprintf("%.3f",peak.fit.results$x.peak),"mm"),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0

grid::grid.text(paste("Bremsstrahlung at surface =", sprintf("%.3f",brems.at.surface),""),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0


grid::grid.text(paste("Water density =", g.cm3.rho.water,"g/cm3"),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0

grid::grid.text(paste("Algorithm =", df.meta.group.sel$alg),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0

if(df.meta.group.sel$alg %in% c("ic4","ic.avg")){
# Only say anything about pol. and recombination correction for ICs

if(!do.polarity.correction){
grid::grid.text(paste("Do polarity correction =", "No"),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0
}

if(!do.recombination.correction){
grid::grid.text(paste("Do recombination correction =", "No"),
                  x = grid::unit(x0, "npc"),
                  y = grid::unit(y0, "npc"),
                  just = 0,
                  gp = grid::gpar(cex = cex0))
y0 <- y0 - dy0
}
}# ICs
}

########################################


########################################
#' get.MP3.filenames
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export get.MP3.filenames
get.MP3.filenames <- function(pn,token.vec=c("mcc","PDD")){
print("Welcome to get.MP3.filenames")
print("Looking for MP3 (mcc) files in folder:")
print(pn)
file.vec  <- dir(pn,recursive=FALSE)

# Require that file names contain all tokens (AND)
if(length(token.vec)>0){
  ok <- rep(TRUE,length(file.vec))
  for(token in token.vec){
    if((!token=="") & (!is.na(token))){
      ok <- ok & stringr::str_detect(file.vec, token, negate = FALSE)
    }
  }
  file.vec <- file.vec[ok]
} # Tokens
print(paste("Found",length(file.vec),"MP3 scan files with given tokens"))
return(file.vec)
} # get.MP3.filenames


##########################################
#' read.MP3.file
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export read.MP3.file
read.MP3.file <- function(pn,fn="E12 NONE 25X25 PDD TBA 260805 15'01.mcc"){
print("Welcome to read.MP3.file")
print(paste("Reading file:",fn))
print(paste("in folder:",pn))
fn.full <- paste(pn,fn,sep="")

df <- NULL
ok <- file.exists(fn.full)

if(!ok){
  print("This file does not exist!")
}

if(ok){
# print("I confirm that file actually exists.")

  LL <- readLines(fn.full)

  # I assume that there is only one BEGIN/END section in the file.
  # If this is not the case, I'll suggest that you break the orginal
  # file into multiple sub-files (at least for now).

  i.start <- grep("BEGIN_DATA",LL) + 1
  i.stop <- grep("END_DATA",LL) - 1

  write(LL[i.start:i.stop],"clanMP3-junk-temp-file-can-be-deleted.txt")

  df <- read.table("clanMP3-junk-temp-file-can-be-deleted.txt",sep="")

 # We assume three columns: mm  field.signal monitor.signal
 # However, sometimes we do not have a monitor signal.
 # Add a monitor signal, if it is missing
  if(ncol(df)==2){
    df %>%
    mutate(V3=1)->
    df
  }

  date.txt <- stringr::str_extract(fn, "\\b\\d{6}\\b")

  clock.txt <- stringr::str_extract(fn, "(\\d{2})'(\\d{2})")

  # Convert: "260830" -> "30.08.2026"
  xx <- date.txt
  yy <- substring(xx,1,2)
  mm <- substring(xx,3,4)
  dd <- substring(xx,5,6)
  date.txt2 <- paste(dd,".",mm,".","20",yy,sep="")

  # Convert: "15'15" -> "15:15"
  xx <- clock.txt
  hh <- substring(xx,1,2)
  mm <- substring(xx,4,5)
  clock.txt2 <- paste(hh,":",mm,sep="")


  dayno <- clanTools::dayno.calc(Tday = date.txt2, Ttime = clock.txt2, ref.date = "31.12.2013", ref.time = "00:00")

  scan.id <- paste(date.txt,"-",clock.txt2,sep="")


  df %>%
  rename(mm=V1) %>%
  rename(signal=V2) %>%
  rename(monitor=V3) %>%
  mutate(date.txt=date.txt2) %>%
  mutate(clock.txt=clock.txt2) %>%
  mutate(dayno = dayno) %>%
  mutate(scan.id=scan.id) %>%
  mutate(fn=fn) ->
  df
}


return(df)
} # read.MP3.file

####################################################
#' read.MP3.files
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export read.MP3.files
read.MP3.files <- function(pn,fn.vec="E12 NONE 25X25 PDD TBA 260805 15'01.mcc"){
print("Welcome to read.MP3.files")
df <- NULL
scan.no <- 1
for(fn in fn.vec){
  df0 <- read.MP3.file(pn,fn)
  ok <- !is.null(df0)
  if(!ok){
    stop("Missing file!!!")
   }
  if(ok){
    df0 %>%
    mutate(scan.no = scan.no) ->
    df0
    if(is.null(df)){df <- df0} else {df <- rbind(df,df0)}
    scan.no <- scan.no + 1
  }
} # loop


return(df)
} # end read.MP3.files

####################################################


#' clanMP3.renumber.df.by.dayno
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export clanMP3.renumber.df.by.dayno
clanMP3.renumber.df.by.dayno <- function(df){
# Overwrite scan.no so that everything is sorted by dayno
df %>%
arrange(dayno,mm,fn) %>%
mutate(temp =  ifelse(fn==lag(fn),0,1)) %>%
mutate(temp = ifelse(is.na(temp),1,temp)) %>%
mutate(scan.no = cumsum(temp)) %>%
select(-temp) ->
df
}

####################################################



#' do.analysis.electron.PDD.one.group
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export do.analysis.electron.PDD.one.group
do.analysis.electron.PDD.one.group <- function(df,
df.meta.group.sel=NULL,
mm.max.fit=5,
pct.R50.fit=20,
g.cm3.rho.water = 0.99821,
do.polarity.correction=TRUE,
do.recombination.correction=TRUE,
plt.param=list(aspect=0.5, cex.lab=1.5,cex.strip=1.2,cex.scale=1.5,cex.txt=0.8,strip.height=2.5,x0.txt=0.6,y0.txt=0.89,dy0.txt=0.035,nmax.txt=43)){

print("Welcome to do.analysis.electron.PDD.one.group")

gid.sel <- df.meta.group.sel$gid
gid.txt.sel <- df.meta.group.sel$gid.txt

print(df.meta.group.sel)

flist <- df.meta.group.sel$flist
flist <- stringr::str_split_1(flist," ")

df %>%
filter(scan.id %in%  flist) ->
df.sel

alg <- df.meta.group.sel$alg

df.sel %>%
mutate(signal = signal / monitor) %>%
group_by(mm,HV,beam,cm.ssd,MU.min,det,det.mon) %>%
summarize(signal = mean(signal,na.rm=TRUE)) %>%
mutate(HV.abs = abs(HV)) ->
df.sel

if(alg=="ic4"){

sort(unique(df.sel$HV)) -> HV.vec

print("HV.vec =")
print(HV.vec)
if(length(HV.vec)==4){
df.HV <- data.frame(HV=HV.vec,HV.group=c("opposite","opposite.reduced","reduced","main"))
}

# Recombination correction coefficients (a0, a1, and a2) from TRS-398
df.TVM.coeff <- TRS398.get.df.TVM.coeff()

df.sel %>%
left_join(df.HV) %>%
group_by(mm) %>%
mutate(signal.main =  signal[HV.group=="main"] ) %>%
mutate(signal.pol = 0.5 * (signal[HV.group=="main"] + signal[HV.group=="reduced"])) %>%
mutate(signal.pol.red = 0.5 * (signal[HV.group=="reduced"] + signal[HV.group=="opposite.reduced"])) %>%
mutate(k.pol = signal.pol  / mean(signal[HV.group=="main"])) %>%
mutate(k.pol = ifelse(do.polarity.correction,k.pol,1)) %>%
#
mutate(signal.pol = k.pol * signal.main) %>%
#
mutate(HV.ratio = mean(HV[HV.group=="main"]) / mean(HV[HV.group=="reduced"])) %>%
left_join(df.TVM.coeff) %>%
mutate(signal.ratio =  mean(signal[HV.group=="main"]) / mean(signal[HV.group=="reduced"])) %>%
mutate(k.s = a0 + a1*signal.ratio+a2*signal.ratio^2)  %>%
mutate(k.s = ifelse(do.recombination.correction,k.pol,1)) %>%
mutate(signal.pol.s = signal.pol *k.s) %>%
filter(HV.group=="main") ->
df.sel


# Do polynominal fit to data around max.
peak.fit.results <- clanTools::peak.fit.near.max(df.sel$mm ,df.sel$signal.pol.s, x.max.distance=mm.max.fit, poly.order=3)
signal.max <- peak.fit.results$y.peak
signal.half.max <- signal.max/2


ok.fit <- abs(df.sel$signal.pol.s - signal.half.max) < signal.half.max * pct.R50.fit/100

###R50.ion <- approx(df.sel$signal.pol.s[ok.fit],df.sel$mm[ok.fit],signal.half.max)$y
xx <- df.sel$signal.pol.s[ok.fit]
yy <- df.sel$mm[ok.fit]
fm <- lm(yy~xx)
fm.inv <- lm(xx~yy)

mm.R50.ion <- predict(fm,newdata=data.frame(xx=signal.half.max))
g.cm2.R50.ion  <- (mm.R50.ion / 10) *  g.cm3.rho.water

# From TRS-398
g.cm2.R50 <- TRS398.R50.from.R50.ion.g.cm2(g.cm2.R50.ion)



g.cm2.zref <- 0.6 * g.cm2.R50 - 0.1
mm.zref <- (g.cm2.zref / g.cm3.rho.water) * 10




#### EXTRA / repeat to handle normalized plot
df.sel %>%
mutate(signal.pol.s.norm = signal.pol.s / peak.fit.results$y.peak) ->
df.sel

xx <- df.sel$signal.pol.s.norm[ok.fit]
yy <- df.sel$mm[ok.fit]
fm <- lm(yy~xx)
fm.inv <- lm(xx~yy)


#list(cex.lab=1.5,cex.strip=1.2,cex.scale=1.1,cex.txt=1)

plt1 <- lattice::xyplot(signal.pol.s.norm ~ mm|paste(gid.txt.sel),
aspect = plt.param$aspect,
par.strip.text=list(cex=plt.param$cex.strip),
xlab = list("Depth [mm]",cex=plt.param$cex.lab),
ylab = list("Ion. chamber signal (pol. and recombi. corrected) [-]",cex=plt.param$cex.lab),
scales=list(cex=plt.param$cex.scale),
data=df.sel,
panel=panel.electron.beam.analysis,
fm.inv=fm.inv,
peak.fit.results=peak.fit.results,
mm.R50.ion=mm.R50.ion,
g.cm2.R50=g.cm2.R50,
mm.zref=mm.zref,
g.cm3.rho.water=g.cm3.rho.water,
plt.param=plt.param,
do.polarity.correction=do.polarity.correction,
do.recombination.correction=do.recombination.correction,
df.meta.group.sel=df.meta.group.sel)

lat.opt <- list(layout.heights = list(strip = list(x = plt.param$strip.height)))
plt1 <- update(plt1, lattice.options = lat.opt)

print(plt1)

df.sel %>%
mutate(SPR = TRS398.SPR.Burns(g.cm2.R50.ion, mm/10/g.cm3.rho.water)) %>%
mutate(signal.dose = SPR * signal.pol.s) ->
df.sel

print(sort(unique(df.sel$HV)))

} # alg == ic4


if(alg=="ic.avg"){
stop("alg==ic.avg has not been implemented. Sorry!")
} # ic.avg



if(alg=="ssd.avg"){
plt1 <- NULL

df.sel %>%
group_by(mm) %>%
mutate(signal.pol=signal) %>%
mutate(signal.pol.red=NA) %>%
mutate(k.pol=NA) %>%
mutate(HV.ratio=NA) %>%
mutate(a0=NA) %>%
mutate(a1=NA) %>%
mutate(a2=NA) %>%
mutate(signal.ratio=NA) %>%
mutate(k.s=NA) %>%
mutate(signal.pol.s=signal) %>%
mutate(signal.pol=signal) %>%
mutate(mm.R50.ion = 0) %>%
mutate(SPR = 0) %>%
mutate(signal.dose = signal)  -> df.sel

# Do polynominal fit to data around max.
peak.fit.results <- clanTools::peak.fit.near.max(df.sel$mm ,df.sel$signal.pol.s, x.max.distance=mm.max.fit, poly.order=3)
signal.max <- peak.fit.results$y.peak
signal.half.max <- signal.max/2

ok.fit <- abs(df.sel$signal.pol.s - signal.half.max) < signal.half.max * 0.3
###R50.ion <- approx(df.sel$signal.pol.s[ok.fit],df.sel$mm[ok.fit],signal.half.max)$y
xx <- df.sel$signal.pol.s[ok.fit]
yy <- df.sel$mm[ok.fit]
fm <- lm(yy~xx)
fm.inv <- lm(xx~yy)
mm.R50.ion <- predict(fm,newdata=data.frame(xx=signal.half.max))
g.cm2.R50.ion  <- (mm.R50.ion / 10) *  g.cm3.rho.water


# From TRS-398 (no conversion for diodes or diamonds)
g.cm2.R50 <- g.cm2.R50.ion


g.cm2.zref <- 0.6 * g.cm2.R50 - 0.1
mm.zref <- (g.cm2.zref / g.cm3.rho.water) * 10



#### EXTRA / repeat to handle normalized plot
df.sel %>%
mutate(signal.pol.s.norm = signal.pol.s / peak.fit.results$y.peak) ->
df.sel

xx <- df.sel$signal.pol.s.norm[ok.fit]
yy <- df.sel$mm[ok.fit]
fm <- lm(yy~xx)
fm.inv <- lm(xx~yy)

plt1 <- lattice::xyplot(signal.pol.s.norm ~ mm|paste(gid.txt.sel),
aspect = plt.param$aspect,
par.strip.text=list(cex=plt.param$cex.strip),
xlab = list("Depth [mm]",cex=plt.param$cex.lab),
ylab = list("Solid state detector signal [-]",cex=plt.param$cex.lab),
scales=list(cex=plt.param$cex.scale),
data=df.sel,
panel=panel.electron.beam.analysis,
fm.inv=fm.inv,
peak.fit.results=peak.fit.results,
mm.R50.ion=mm.R50.ion,
g.cm2.R50=g.cm2.R50,
mm.zref=mm.zref,
g.cm3.rho.water=g.cm3.rho.water,
plt.param=plt.param,
do.polarity.correction=do.polarity.correction,
do.recombination.correction=do.recombination.correction,
df.meta.group.sel=df.meta.group.sel)

lat.opt <- list(layout.heights = list(strip = list(x = plt.param$strip.height)))
plt1 <- update(plt1, lattice.options = lat.opt)

print(plt1)

} # ssd.avg



df.sel %>%
mutate(gid=gid.sel) ->
df.sel

print(head(data.frame(df.sel)))
print("ByeBye from do.grouping.")
return(list(dfG = df.sel,plt=plt1))
} # end do.analysis.electron.PDD.one.group

#############################################################################

#pn.data = "C://data//projects//R//4000-Linac//2026-04-22-Linac-12MeV-electrons-MP3//data//"
#dir(".//data//")


#' clanMP3.electron.demo
#' @param R50.ion.g.cm2 = R50.ion in units of g/cm2
#' @return R50 (i.e. the dose version of R50.ion) in units of g/cm2
#' @export clanMP3.electron.demo
clanMP3.electron.demo <- function(
output.name = "clanMP3-electron-PDD-demo-output",
pn.data = ".//data//"
){
clanDevice::openDevice(output.name)
clanLattice::set.trellis(col=c("blue","black","orange","purple"),pch=c(1,16,4,5,6),cex=c(1,0.6,0.6,0.6,0.6,0.6))

txt <- "
Function: clanMP3.electron.demo
Created: August 7, 2026
Revised: August 9, 2026
Name   : Claus E. Andersen (clan@dtu.dk)

To run demo:

Install and load the following R-packages:
  require(lattice)
  require(dplyr)
  require(stringr)

  require(clanTools)
  require(clanLattice)
  require(clanDevice)
  require(clanMP3)

Note that the github pachages (clanTools etc.) can be installed as
follows:
  pak::pkg_install('claus-e-andersen/clanTools')

The other packages can be installed using:
  install.packages(stringr)

Then run the demo function:
  clanMP3.electron.demo()

Objective: Demonstration of R package clanMP3 to analyse
depth-dose curves in megavoltage electron beams obtained
with the MP3 water phantom system from PTW in Germany.

The package used TRS-398 remommentations for analysis of the
electron depth dose curve. The two-voltage method is used for
recombination correction. The stopping power ratio is
estimated using the David Burns formula.

Here, we analyze data obtained with an ionization chamber
(Roos) and a solid-state detector (fDiamond).

The demo includes example of how to describe each scan with df.meta,
and how multiple scans can be grouped (e.g. for polarity and
recombination corrections) using the data in df.meta.group.

For example, this line in df.meta tells about the first scan with a
Roos chamber:
  data.frame(
    scan.id='260805-14:45',
    HV= 200,
    beam='12 MeV',
    cm2='25x25',
    cm.ssd=100,
    MU.min=600,
    det='TM34001-SN2278',
    det.mon='TM31010-SN5508'
  )

Likewise, a row in the df.meta.group could be:

  data.frame(
    gid='G001',
    gid.txt='Roos (12 MeV)',
    alg='ic4',
    note='None',
    flist=flist.001
  )

where flist.001 is the list of files to be grouped:
flist.001 <- paste(
               '260805-14:45',
               '260805-14:48',
               '260805-14:53',
               '260805-14:57',
               '260805-15:01',sep=' ')

These five files were obtained at different high-voltage settings (+/-200 V
and +/-60 V). There can be multiple repeats of each HV. For example, here
there are two at +200 V and only one at the other HVs.

Note: The scan identifications are derived from the MP3 file names.
"

txtplot(txt)

df.meta <- rbind(
data.frame(scan.id="260805-14:45",HV= 200,beam="12 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260805-14:48",HV=-200,beam="12 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260805-14:53",HV= -50,beam="12 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260805-14:57",HV=  50,beam="12 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260805-15:01",HV= 200,beam="12 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
#
data.frame(scan.id="260806-13:16",HV= 200,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-13:20",HV=-200,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-13:23",HV= -50,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-13:27",HV=  50,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-13:31",HV= 200,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
#
data.frame(scan.id="260806-13:34",HV= 200,beam="20 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-13:37",HV=-200,beam="20 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-13:40",HV= -50,beam="20 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-13:44",HV=  50,beam="20 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-13:47",HV= 200,beam="20 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM34001-SN2278",det.mon="TM31010-SN5508"),
#
data.frame(scan.id="260806-17:20",HV=   0,beam="20 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-17:23",HV=   0,beam="20 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
#
data.frame(scan.id="260806-17:29",HV=   0,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-17:31",HV=   0,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
#
data.frame(scan.id="260806-17:34",HV=   0,beam="12 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
data.frame(scan.id="260806-17:37",HV=   0,beam="12 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
#
# Min cable in beam (better resolution):
data.frame(scan.id="260807-14:46",HV=   0,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
data.frame(scan.id="260807-14:59",HV=   0,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
# Max cable in beam:
data.frame(scan.id="260807-15:13",HV=   0,beam="6 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
#
data.frame(scan.id="260807-16:19",HV=   0,beam="12 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
data.frame(scan.id="260807-16:54",HV=   0,beam="12 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
#
data.frame(scan.id="260807-17:17",HV=   0,beam="20 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508"),
data.frame(scan.id="260807-17:33",HV=   0,beam="20 MeV",cm2="25x25",cm.ssd=100,MU.min=600,det="TM60025-SN253287",det.mon="TM31010-SN5508")
)

# Algorithms (alg):
# ic4 = the raw files need to have +/- main HV and +/- reduced HV
# ssd.avg = simple avegage of all files

# Not implemented:
# ic2 = the raw files need to have +/- main HV (only pol. correction, no recombination correction)
# ic.avg = simple avegage of all files + stopping pow. correction

flist.001 <- paste("260805-14:45","260805-14:48","260805-14:53","260805-14:57","260805-15:01",sep=" ")
flist.002 <- paste("260806-13:16","260806-13:20","260806-13:23","260806-13:27","260806-13:31",sep=" ")
flist.003 <- paste("260806-13:34","260806-13:37","260806-13:40","260806-13:44","260806-13:47",sep=" ")
flist.004 <- paste("260806-17:20","260806-17:23",sep=" ")
flist.005 <- paste("260806-17:29","260806-17:31",sep=" ")
flist.006 <- paste("260806-17:34","260806-17:37",sep=" ")

df.meta.group <- rbind(
#data.frame(gid="G001",gid.txt="Roos (12 MeV)",alg="ic4", note="None",                    flist=flist.001),
#data.frame(gid="G002",gid.txt="Roos (6 MeV)",alg="ic4", note="None",                    flist=flist.002),
data.frame(gid="G003",gid.txt="Roos (20 MeV)",alg="ic4", note="None",                    flist=flist.003),
#
#data.frame(gid="G004",gid.txt="fDiamond (20 MeV)",alg="ssd.avg", note="None",                    flist=flist.004),
#data.frame(gid="G005",gid.txt="fDiamond (6 MeV)",alg="ssd.avg", note="None",                    flist=flist.005),
#data.frame(gid="G006",gid.txt="fDiamond (12 MeV)",alg="ssd.avg", note="None",                    flist=flist.006),
#
#data.frame(gid="G007",gid.txt="fDiamond (6 MeV)",alg="ssd.avg", note="Min cable in beam",       flist="260807-14:46"),
#data.frame(gid="G008",gid.txt="fDiamond (6 MeV)",alg="ssd.avg", note="Min cable in beam",       flist="260807-14:59"),
#data.frame(gid="G009",gid.txt="fDiamond (6 MeV)",alg="ssd.avg", note="Max cable in beam",       flist="260807-15:13"),
#
#data.frame(gid="G010",gid.txt="fDiamond (12 MeV)",alg="ssd.avg", note="Min cable in beam",       flist="260807-16:19"),
#data.frame(gid="G011",gid.txt="fDiamond (12 MeV)",alg="ssd.avg", note="Min cable in beam. Rezero.",flist="260807-16:54"),
#
data.frame(gid="G012",gid.txt="fDiamond (20 MeV)",alg="ssd.avg", note="Min cable in beam",       flist="260807-17:17")
#data.frame(gid="G013",gid.txt="fDiamond (20 MeV)",alg="ssd.avg", note="Max cable in beam",       flist="260807-17:33")
)

#######################################################
# Now acquire the data
#######################################################
#pn.root <- "C://data//projects//R//4000-Linac//2026-04-22-Linac-12MeV-electrons-MP3//"
#pn.data <- paste(pn.root,"data-special//",sep=""

# Only get the PDD-files (more tokens can be added to narrow the list)
file.vec <- get.MP3.filenames(pn.data,c("mcc","PDD"))

# Note that the data will be returned with an id, a number and time information
df <- read.MP3.files(pn.data,file.vec)

df %>%
left_join(df.meta) %>%
filter(!is.na(beam)) ->
df

# We have a number for each scan. We like to reorder
# the data after the time of acquisition (not the order
# of the fvec = alphabetic order of file names).
df <- clanMP3.renumber.df.by.dayno(df)

# So, far we have only been dealing with individual scans (single
# files). Now we combine files. Most inportantly, we can
# combine scans obtained at different high-voltage settings
# to correct ionization chamber measurements for polarity
# and recombination. Or we may want to merge multiple
# diode scans. We can only meaningfully group something
# that has been obtained at identical conditions (like
# same beam energy, field size, mm-steps etc).


#######################################################
# Print tables with df.meta and df.meta.group to the report

pretty.func2a <- function(x, col.num = 1){
if(is.numeric(x)){
y <- round(x, digits=4)
if(col.num==2){y <- sprintf.ca("%.0f", round(x,0))}
if(col.num==3){y <- sprintf.ca("%.2f", round(x,2))}
if(col.num==4){y <- sprintf.ca("%.2f", round(x,2))}
if(col.num==5){y <- sprintf.ca("%.2f", round(x,2))}
if(col.num==6){y <- sprintf.ca("%.0f", round(x,0))}
if(col.num==7){y <- sprintf.ca("%.3f", round(x,3))}
if(col.num==8){y <- sprintf.ca("%.3f", round(x,3))}
if(col.num==9){y <- sprintf.ca("%.0f", round(x,0))}
if(col.num==10){y <- sprintf.ca("%.3f", round(x,3))}
if(col.num==11){y <- sprintf.ca("%.3f", round(x,3))}
if(col.num==12){y <- sprintf.ca("%.3f", round(x,3))}
x <- y
x
}
else x}

# df.meta table
line.height=line.height0 <- 0.026
PP <- list(0.05,0.97,1)
PP <- txtplot("df.meta: \n", new=T, PP, cex=0.5,line.height=line.height0)
PP <- txtplot(data.frame(df.meta),new=F,PP,cex=0.5,
pretty.func = pretty.func2a,col.sign="",line.height=line.height0)


# df.meta.group table
df.temp <- df.meta.group
df.temp$flist <- clanTools::string.begin.end(df.temp$flist,27,35)
df.temp$note<- clanTools::string.begin.end(df.temp$note,27,35)
PP <- list(0.05,0.97,1)
PP <- txtplot("df.meta.group: \n", new=T, PP, cex=0.5,line.height=line.height0)
PP <- txtplot(data.frame(df.temp),new=F,PP,cex=0.5,
pretty.func = pretty.func2a,col.sign="",line.height=line.height0)


###############################################
# Analyze all groups in df.meta.group
# The fits used in the analysis of the electron depth dose curves can be
# controlled using the parameters:
# mm.max.fit=8, poly.order=3 and  pct.R50.fit = 30

dfG <- NULL
for(i in 1:nrow(df.meta.group)){
  print(i)

  GG <- do.analysis.electron.PDD.one.group(df,
                                          df.meta.group[i,],
                                           mm.max.fit = 5,
                                           pct.R50.fit = 30,
                                           do.polarity.correction=TRUE,
                                           do.recombination.correction=TRUE)
  if(is.null(dfG)){dfG <- GG$dfG} else {dfG <- rbind(dfG,GG$dfG)}
}
dfG$beam <- ordered(dfG$beam,levels=c("6 MeV","12 MeV","20 MeV"))

# We need to normalize the curves:
dfG %>%
group_by(gid) %>%
summarize(max.signal.pol.s=clanTools::peak.fit.near.max(mm,signal.pol.s)$y.peak,
          max.signal.dose=clanTools::peak.fit.near.max(mm,signal.dose)$y.peak) ->
dfG.norm

dfG %>%
left_join(dfG.norm) ->
dfG

# Export main results
# df  contains the main results of the individual scans
# dfG containg the key grouped results
write.table(df.meta,paste(output.name,"-df-meta.txt",sep=""),sep=";",row.names=FALSE)
write.table(df.meta.group,paste(output.name,"-df-meta-group.txt",sep=""),sep=";",row.names=FALSE)
write.table(df,paste(output.name,"-df.txt",sep=""),sep=";",row.names=FALSE)
write.table(dfG,paste(output.name,"-dfG.txt",sep=""),sep=";",row.names=FALSE)

##################################
# Select two 20 MeV curves for further analysis:
dfG %>%
filter(mm < 9970) %>%
#filter(beam=="20 MeV") %>%
filter(gid %in% c("G003","G012","G012")) ->
dfplt


# stip
lat.opt <- list(layout.heights = list(strip = list(x = 1.8)))
clanLattice::set.trellis(col=c("red","blue","black","orange","purple"),pch=c(1,16,4,5,6),cex=c(1,0.6,0.6,0.6,0.6,0.6))

#unique(df$id)
plt1 <- lattice::xyplot(I(signal.pol.s/max.signal.pol.s) ~ mm|beam,
#ylim=c(0,0.1),
#layout=c(1,1),
auto.key = list(columns=3),
group=gid,data=dfplt,
panel=function(x,y,...){
panel.grid(h=-1,v=10)
panel.xyplot(x,y,...)
panel.abline(h=0,lty="dashed")
panel.abline(v=0,lty="dashed")
})
plt1 <- update(plt1, lattice.options = lat.opt)


plt2 <- lattice::xyplot(I(signal.dose/max.signal.dose)~ mm|paste(beam,"(IC stop.power corrected)"),
#ylim=c(0,0.1),
#scales=list(x=list(at=c(0,10,20,30,40,50,60,70,80,90,100,110,120,130,140,150))),
#layout=c(1,3),
auto.key = list(columns=3),
group=gid,data=dfplt,
panel=function(x,y,...,groups=groups,subscripts=subscripts){
panel.grid(h=-1,v=10)
panel.xyplot(x,y,...,groups=groups,subscripts=subscripts)
panel.abline(h=0,lty="dashed")
panel.abline(v=0,lty="dashed")
})
plt2 <- update(plt2, lattice.options = lat.opt)


clanLattice::print.trellis.plots(list(plt1,plt2),x.overlap=0.007)


clanDevice::closeDevice()

print("ByeBye from clanMP3.electron.demo.")
}# end clanMP3.electron.demo


#clanMP3.electron.demo()
#}
