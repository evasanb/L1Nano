#!/usr/bin/env python
import math  
import ROOT
import pandas as pd 
import numpy as np
from array import array
from ROOT import TH1F, TH2F, TCanvas, TFile, TTree, std, TChain

# Remove stat boxes 
ROOT.gStyle.SetOptStat(0)

# Load the root file
input_files = [f"output PU200/output_Phase2_L1T_ext_{i}.root" for i in range(1, 16)]
chain = TChain("Events")  # Use TChain to handle multiple files
for fname in input_files:
    chain.Add(fname)
df = ROOT.RDataFrame(chain) # un dataframe nos permite transformar las ntuplas en una tabla. "Events" es el 
                                     # tree que sacamos del archivo file (2o argumento)

# What's in the file?
df.Describe().Print() # describe las columnas que hay en la DataFrame y lo imprime en pantalla

# Define physical variables using conversion factors  
scalez = 1500./65536
scalek = 2./65536
df=df.Define("L1Phase2MuDTThDigi_zPhys","L1Phase2MuDTThDigi_z* %f" %scalez) # permite definir una nueva columna en RDataFrame.
                                                                           # "L1Phase2MuDTThDigi_zPhys" es el nombre de la nueva 
                                                                           # columna y "L1Phase2MuDTThDigi_z * %f" % scale define
                                                                           # los datos de dicha columna: multiplica el valor de 
                                                                           # L1Phase2MuDTThDigi_z por scale. Al poner %f insertamos
                                                                           # un valor flotante (doble) en una cadena de texto. El 
                                                                           # valor se especifica al final: %scale. EN MIS PALABRAS:
                                                                           # multiplica la variable por un valor y lo guarda en la 
                                                                           # tabla en forma de texto
df=df.Define("L1Phase2MuDTThDigi_kPhys","L1Phase2MuDTThDigi_k* %f" %scalek)

# Define theta and eta, which depend on k
df=df.Define("L1Phase2MuDTThDigi_theta","atan(1./L1Phase2MuDTThDigi_kPhys)")
df=df.Define("L1Phase2MuDTThDigi_eta","-pow(-1,(L1Phase2MuDTThDigi_z<0))*log( abs(tan(L1Phase2MuDTThDigi_theta/2) ))")

# +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# MARIA'S CODE
# +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# First plot variables for a fast validation 

# Crea un histograma a partir de una columna específica de un tree. "histo_whNum" es el nombre del histograma, "Wheel" es el título 
# del histograma, 7 es el número de bins y -3,3 es el rango del eje x. "L1Phase2MuDTThDigi_whNum" es el nombre de la variable del 
# TTree que usamos para rellenar el histograma.
histo_whNum=df.Histo1D(("histo_whNum","Wheel",7,-3,3),"L1Phase2MuDTThDigi_whNum")
histo_stNum=df.Histo1D(("histo_stNum","Station",4,1,5),"L1Phase2MuDTThDigi_stNum")
histo_scNum=df.Histo1D(("histo_scNum","Sector",12,0,12),"L1Phase2MuDTThDigi_scNum")
histo_quality=df.Histo1D(("histo_quality","Quality",10,0,10),"L1Phase2MuDTThDigi_quality")
histo_z=df.Histo1D(("histo_z","z (raw)",1500,-33000,33000),"L1Phase2MuDTThDigi_z")
histo_k=df.Histo1D(("histo_k","k (raw)",100,-66000,66000),"L1Phase2MuDTThDigi_k")     
histo_zPhys=df.Histo1D(("histo_zPhys","z (phys)",100,-750,750),"L1Phase2MuDTThDigi_zPhys")
histo_kPhys=df.Histo1D(("histo_kPhys","k (phys)",70,-2,2),"L1Phase2MuDTThDigi_kPhys")
histo_t0=df.Histo1D(("histo_t0","t0",400,400,800),"L1Phase2MuDTThDigi_t0")
histo_chi2=df.Histo1D(("histo_chi2","chi2",100,0,10000),"L1Phase2MuDTThDigi_chi2")
histo_bx=df.Histo1D(("histo_bx","bx",30,0,30),"L1Phase2MuDTThDigi_bxNum")
histo_t0=df.Histo1D(("histo_t0","t0",200,500,700),"L1Phase2MuDTThDigi_t0")
histo_NThetas=df.Histo1D(("histo_NThetas","nThetas",10,0,10),"nL1Phase2MuDTThDigi")
histo_NPhis=df.Histo1D(("histo_NPhis","nPhis",10,0,10),"nL1Phase2MuDTPhDigi")
histo_theta=df.Histo1D(("histo_theta","theta",70,-3.2,3.2),"L1Phase2MuDTThDigi_theta")
histo_eta=df.Histo1D(("histo_eta","eta",70,-3,3),"L1Phase2MuDTThDigi_eta")

# Plot 2D histograms to study dependence with wheel
# Para histogramas con dos variables los argumentos de Histo2D son idénticos que para Histo1D solo que ahora incluimos el nombre del
# histograma, el título del mismo, el número de bins y el rango del eje x y el número de bins y el rango del eje y. Después escribimos
# la variable que dibujamos en el eje x y por último la variable que dibujamos en el eje y.
histo_zPhys_wh=df.Histo2D(("histo_zPhys_wh","zPhys vs wh",7,-3,3,1500,-750,750),"L1Phase2MuDTThDigi_whNum","L1Phase2MuDTThDigi_zPhys")
histo_kPhys_wh=df.Histo2D(("histo_kPhys_wh","kPhys vs wh",7,-3,3,100,-2,2),"L1Phase2MuDTThDigi_whNum","L1Phase2MuDTThDigi_kPhys")
histo_eta_wh=df.Histo2D(("histo_eta_wh","eta vs wh",7,-3,3,100,-3,3),"L1Phase2MuDTThDigi_whNum","L1Phase2MuDTThDigi_eta")
histo_theta_wh=df.Histo2D(("histo_theta_wh","theta vs wh",7,-3,3,100,-3.2,3.2),"L1Phase2MuDTThDigi_whNum","L1Phase2MuDTThDigi_theta")

# Check also quality vs t0 
histo_quality_t0=df.Histo2D(("histo_quality_t0","Quality vs t0",10,0,10,200,500,700),"L1Phase2MuDTThDigi_quality","L1Phase2MuDTThDigi_t0")  

# check occupancy as well (vs wheel and station)
histo_Occupancy=df.Histo2D(("histo_wh_st","NThetas in wh/st",7,-3,3,4,1,5),"L1Phase2MuDTThDigi_whNum","L1Phase2MuDTThDigi_stNum")

# Let's save the figures. Creamos los canvas.
c0=TCanvas("c","c",800,600)
c0.Divide(2,2)
c0.cd(1)
histo_whNum.Draw()
histo_whNum.SetXTitle("whNum")
c0.cd(2)
histo_stNum.Draw()
histo_stNum.SetXTitle("stNum")
c0.cd(3)
histo_scNum.Draw()
histo_scNum.SetXTitle("scNum")
c0.cd(4)
histo_NThetas.Draw()
histo_NThetas.SetXTitle("nThetas")
# c0.SaveAs("histo_basic_phiFilter.png")

c=TCanvas("c","c",800,600)
c.Divide(2,3)
c.cd(1)
histo_k.Draw()
histo_k.SetXTitle("k")
c.cd(2)
histo_z.Draw()
histo_z.SetXTitle("z")
c.cd(3)
histo_t0.Draw()
histo_t0.SetXTitle("t0")
c.cd(4)
histo_chi2.Draw()
c.cd(4).SetLogy()
histo_chi2.SetXTitle("chi2")
c.cd(5)
histo_bx.Draw()
histo_bx.SetXTitle("bx")
c.cd(6)
histo_quality.Draw()
histo_quality.SetXTitle("quality")
# c.SaveAs("histo_variables_phiFilter.png")

can2D_0=TCanvas("can2D_0","c2",800,600)
histo_kPhys_wh.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
histo_kPhys_wh.SetYTitle("k (phys)")
histo_kPhys_wh.SetXTitle("wh")
# can2D_0.SaveAs("histo_kPhys_wh_phiFilter.png")   

histo_zPhys_wh.Draw("colz")
histo_zPhys_wh.SetYTitle("z (phys)")
histo_zPhys_wh.SetXTitle("wh")
# can2D_0.SaveAs("histo_zPhys_wh_phiFilter.png")  

histo_eta_wh.Draw("colz")
histo_eta_wh.SetYTitle("eta")
histo_eta_wh.SetXTitle("wh")
# can2D_0.SaveAs("histo_eta_wh_phiFilter.png")  

histo_theta_wh.Draw("colz")
histo_theta_wh.SetYTitle("theta")
histo_theta_wh.SetXTitle("wh")
# can2D_0.SaveAs("histo_theta_wh_phiFilter.png")  

histo_quality_t0.Draw("colz")
histo_quality_t0.SetYTitle("t0")
histo_quality_t0.SetXTitle("quality")
# can2D_0.SaveAs("histo_quality_t0_phiFilter.png")

histo_Occupancy.Draw("colz")
histo_Occupancy.SetYTitle("stNum")
histo_Occupancy.SetXTitle("whNum")
histo_Occupancy.SetZTitle("nThetas")
# can2D_0.SaveAs("histo_Occupancy_phiFilter.png")

c3=TCanvas("c3","c",800,600)
c3.Divide(2,2)
c3.cd(1)
histo_kPhys.Draw()
histo_kPhys.SetXTitle("k (phys)")
histo_kPhys.SetLineColor(ROOT.kBlack)
c3.cd(2)
histo_zPhys.Draw()
histo_zPhys.SetXTitle("z (phys)")
histo_zPhys.SetLineColor(ROOT.kBlack)
c3.cd(3)
histo_eta.Draw()
histo_eta.SetXTitle("eta")
histo_eta.SetLineColor(ROOT.kBlack)
c3.cd(4)
histo_theta.Draw()
histo_theta.SetXTitle("theta")
histo_theta.SetLineColor(ROOT.kBlack)
#c3.SaveAs("histo_physics_phiFilter.png")

c4=TCanvas("c4","c",800,600)
histo_stNum.Draw()
histo_stNum.SetXTitle("stNum")
# c4.SaveAs("histo_stNum_phiFilter.png")

# Now let's compare the variables for each wheel
# This could be a second macro

# To filter since we are using dataframes we need to define new variables.
# (A simple Filter, eg 'Filter("ROOT::VecOps::Any(L1Phase2MuDTThDigi_whNum == 2)","wh==2") 
#  would return a mix of TPs of wheels for events in which there is at least a primitive
# in wh==2, which is not what we want. 
# This would have been clearer with loops instead of dataframes. )

histo_eta_wh_filtered={} # así se crea un directorio vacío pero no se especifica de qué tipo. Esto se hace automáticamente al 
                         # rellenar la variable.
histo_zPhys_filtered={}
histo_kPhys_filtered={}
histo_eta_filtered={}
histo_theta_filtered={}
histo_stNum_filtered={}

namesWheels=["M2","M1","0","1","2"]
colors=[ROOT.kRed,ROOT.kMagenta,ROOT.kBlue,ROOT.kTeal,ROOT.kGreen+2]

for i,wheelNumber in enumerate(namesWheels): # enumerate devuelve pares (índice, valor). En este caso: 
                                             # (0, M2
                                             #  1, M1
                                             #  2, 0 
                                             #   ... )
  wheel = i-2

# al hacer "filtered_zPhys_" + wheelNumber tendremos, para la rueda -2: "filtered_zPhys_M2". Al hacer 
# L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == %d] tendremos la variable zPhys para aquellos muones que cumplen 
# whNum = cierto valor. %d se utiliza para números enteros, %f para flotantes y %s para texto.
  df = df.Define("filtered_zPhys_" + wheelNumber, "L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == %d]" % wheel)
  df = df.Define("filtered_kPhys_" + wheelNumber, "L1Phase2MuDTThDigi_kPhys[L1Phase2MuDTThDigi_whNum == %d]" % wheel)
  df = df.Define("filtered_theta_" + wheelNumber, "L1Phase2MuDTThDigi_theta[L1Phase2MuDTThDigi_whNum == %d]" % wheel)
  df = df.Define("filtered_eta_" + wheelNumber, "L1Phase2MuDTThDigi_eta[L1Phase2MuDTThDigi_whNum == %d]" % wheel)
  df = df.Define("filtered_stNum_" + wheelNumber, "L1Phase2MuDTThDigi_stNum[L1Phase2MuDTThDigi_whNum == %d]" % wheel)

# en python con ROOT puedo utilizar un diccionario para almacenar histogramas indexados con nombres
  histo_zPhys_filtered[wheelNumber]=df.Histo1D(("histo_zPhys_filt_" +wheelNumber,"z (phys)",100,-750,750),"filtered_zPhys_"+wheelNumber)
  histo_kPhys_filtered[wheelNumber]=df.Histo1D(("histo_kPhys_filt" +wheelNumber,"k (phys)",70,-2,2),"filtered_kPhys_"+wheelNumber)
  histo_eta_filtered[wheelNumber]=df.Histo1D(("histo_eta_filt" +wheelNumber,"eta",70,-3,3),"filtered_eta_"+wheelNumber)
  histo_theta_filtered[wheelNumber]=df.Histo1D(("histo_theta_filt" + wheelNumber,"theta",70,-3.2,3.2),"filtered_theta_"+wheelNumber)
  histo_stNum_filtered[wheelNumber]=df.Histo1D(("histo_stNum_filt" + wheelNumber,"stNum",4,1,5),"filtered_stNum_"+wheelNumber)

  c3.cd(1)
  histo_kPhys_filtered[wheelNumber].SetLineColor(colors[i])
  histo_kPhys_filtered[wheelNumber].Draw("same")
  c3.cd(2)
  histo_zPhys_filtered[wheelNumber].SetLineColor(colors[i])
  histo_zPhys_filtered[wheelNumber].Draw("same")
  c3.cd(3)
  histo_eta_filtered[wheelNumber].SetLineColor(colors[i])
  histo_eta_filtered[wheelNumber].Draw("same")
  c3.cd(4) 
  histo_theta_filtered[wheelNumber].SetLineColor(colors[i])
  histo_theta_filtered[wheelNumber].Draw("same")

  c4.cd()
  histo_stNum_filtered[wheelNumber].SetLineColor(colors[i]) 
  histo_stNum_filtered[wheelNumber].Draw("same")  

# c3.SaveAs("histo_comparisonwheels.png")
# c4.SaveAs("histo_stNum_comparisonwheels.png")

# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# comparison between emulator and software
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# Creamos nuevos branches para las comparaciones de z y k con zCMSSW y kCMSSW. 
df=df.Define("L1Phase2MuDTThDigi_zComp","(L1Phase2MuDTThDigi_z - L1Phase2MuDTThDigiExt_zCMSSW) * %f" %scalez)
df=df.Define("L1Phase2MuDTThDigi_kComp","(L1Phase2MuDTThDigi_k - L1Phase2MuDTThDigiExt_kCMSSW) * %f" %scalek)

# Creamos nuevos branches para thetaCMSSW y etaCMSSW
df=df.Define("L1Phase2MuDTThDigiExt_thetaCMSSW","atan(1./(L1Phase2MuDTThDigiExt_kCMSSW*%f))" %scalek)
df=df.Define("L1Phase2MuDTThDigiExt_etaCMSSW","-pow(-1,(L1Phase2MuDTThDigiExt_zCMSSW<0))*log( abs(tan(L1Phase2MuDTThDigiExt_thetaCMSSW/2) ))")

# Creamos nuevos branches para las comparaciones de theta y eta con thetaCMSSW y etaCMSSW.
df=df.Define("L1Phase2MuDTThDigi_thetaComp","L1Phase2MuDTThDigi_theta - L1Phase2MuDTThDigiExt_thetaCMSSW")
df=df.Define("L1Phase2MuDTThDigi_etaComp","L1Phase2MuDTThDigi_eta - L1Phase2MuDTThDigiExt_etaCMSSW")

# Definimos los histos
histo_zComp=df.Histo1D(("histo_zComp","z-zCMSSW",50,-2,2),"L1Phase2MuDTThDigi_zComp")
histo_kComp=df.Histo1D(("histo_kComp","k-kCMSSW",50,-2,2),"L1Phase2MuDTThDigi_kComp")
histo_thetaComp=df.Histo1D(("histo_thetaComp","theta-thetaCMSSW",50,-3.2,3.2),"L1Phase2MuDTThDigi_thetaComp")
histo_etaComp=df.Histo1D(("histo_etaComp","eta-etaCMSSW",50,-3,3),"L1Phase2MuDTThDigi_etaComp")

# Creamos el canvas

c5=TCanvas("c5","c",800,600)
c5.Divide(2,2)
c5.cd(1)
histo_zComp.Draw()
histo_zComp.SetXTitle("z - zCMSSW (cm)")
histo_zComp.SetLineColor(ROOT.kBlack)
c5.cd(2)
histo_kComp.Draw()
histo_kComp.SetXTitle("k - kCMSSW")
histo_kComp.SetLineColor(ROOT.kBlack)
c5.cd(3)
histo_etaComp.Draw()
histo_etaComp.SetXTitle("eta - etaCMSSW")
histo_etaComp.SetLineColor(ROOT.kBlack)
c5.cd(4)
histo_thetaComp.Draw()
histo_thetaComp.SetXTitle("theta - thetaCMSSW")
histo_thetaComp.SetLineColor(ROOT.kBlack)
# c5.SaveAs("histo_CMSSW.png")

# Fill the histograms and canvas
histo_z_comparison={}
histo_k_comparison={}
histo_theta_comparison={}
histo_eta_comparison={}

namesWheels=["M2","M1","0","1","2"]
colors=[ROOT.kRed,ROOT.kMagenta,ROOT.kBlue,ROOT.kTeal,ROOT.kGreen+2]

for i,wheelNumber in enumerate(namesWheels): 
  wheel = i-2

  df = df.Define("filtered_zComp_" + wheelNumber, "L1Phase2MuDTThDigi_zComp[L1Phase2MuDTThDigi_whNum == %d]" % wheel)
  df = df.Define("filtered_kComp_" + wheelNumber, "L1Phase2MuDTThDigi_kComp[L1Phase2MuDTThDigi_whNum == %d]" % wheel)
  df = df.Define("filtered_thetaComp_" + wheelNumber, "L1Phase2MuDTThDigi_thetaComp[L1Phase2MuDTThDigi_whNum == %d]" % wheel)
  df = df.Define("filtered_etaComp_" + wheelNumber, "L1Phase2MuDTThDigi_etaComp[L1Phase2MuDTThDigi_whNum == %d]" % wheel)

  histo_z_comparison[wheelNumber]=df.Histo1D(("histo_zComp_filt" + wheelNumber,"z - zCMSSW",50,-2,2),"filtered_zComp_"+wheelNumber)
  histo_k_comparison[wheelNumber]=df.Histo1D(("histo_kComp_filt" + wheelNumber,"k - kCMSSW",50,-2,2),"filtered_kComp_"+wheelNumber)
  histo_theta_comparison[wheelNumber]=df.Histo1D(("histo_thetaComp_filt" + wheelNumber,"theta - thetaCMSSW",50,-3.2,3.2),"filtered_thetaComp_"+wheelNumber)
  histo_eta_comparison[wheelNumber]=df.Histo1D(("histo_etaComp_filt" + wheelNumber,"eta - etaCMSSW",50,-3,3),"filtered_etaComp_"+wheelNumber)

  c5.cd(1)
  histo_z_comparison[wheelNumber].SetLineColor(colors[i])
  histo_z_comparison[wheelNumber].Draw("same")
  c5.cd(2)
  histo_k_comparison[wheelNumber].SetLineColor(colors[i])
  histo_k_comparison[wheelNumber].Draw("same")
  c5.cd(3)
  histo_eta_comparison[wheelNumber].SetLineColor(colors[i])
  histo_eta_comparison[wheelNumber].Draw("same")
  c5.cd(4) 
  histo_theta_comparison[wheelNumber].SetLineColor(colors[i])
  histo_theta_comparison[wheelNumber].Draw("same")

# c5.SaveAs("histo_CMSSWcomparison.png")

# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# Stations study per wheel
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# Creamos un histograma para estudiar la dependencia de las variables z,k,theta,eta con la estación para las ruedas +-2. Primero debemos definir
# una nueva columna con los datos filtrados 
# df = df.Define("filtered_zPhys_wh_2", "L1Phase2MuDTThDigi_zPhys[(L1Phase2MuDTThDigi_whNum == -2)]")
# df = df.Define("filtered_kPhys_wh_2", "L1Phase2MuDTThDigi_kPhys[(L1Phase2MuDTThDigi_whNum == -2)]")
# df = df.Define("filtered_theta_wh_2", "L1Phase2MuDTThDigi_theta[(L1Phase2MuDTThDigi_whNum == -2)]")
# df = df.Define("filtered_eta_wh_2", "L1Phase2MuDTThDigi_eta[(L1Phase2MuDTThDigi_whNum == -2)]")
# df = df.Define("filtered_zPhys_wh2", "L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == 2]")
# df = df.Define("filtered_kPhys_wh2", "L1Phase2MuDTThDigi_kPhys[L1Phase2MuDTThDigi_whNum == 2]")
# df = df.Define("filtered_theta_wh2", "L1Phase2MuDTThDigi_theta[L1Phase2MuDTThDigi_whNum == 2]")
# df = df.Define("filtered_eta_wh2", "L1Phase2MuDTThDigi_eta[L1Phase2MuDTThDigi_whNum == 2]")

# histo_zStation_wh_2 = df.Histo1D(("histo_zStation_wh_2","z (phys)", 50,-750,0), "filtered_zPhys_wh_2")
# histo_zStation_wh2 = df.Histo1D(("histo_zStation_wh2","z (phys)", 50,0,750), "filtered_zPhys_wh2")
# histo_kStation_wh_2 = df.Histo1D(("histo_kStation_wh_2","k (phys)", 50,-2,2), "filtered_kPhys_wh_2")
# histo_kStation_wh2 = df.Histo1D(("histo_kStation_wh2","k (phys)", 50,-2,2), "filtered_kPhys_wh2")
# histo_thetaStation_wh_2 = df.Histo1D(("histo_thetaStation_wh_2","theta", 50,-3.2,3.2), "filtered_theta_wh_2")
# histo_thetaStation_wh2 = df.Histo1D(("histo_thetaStation_wh2","theta", 50,-3.2,3.2), "filtered_theta_wh2")
# histo_etaStation_wh_2 = df.Histo1D(("histo_etaStation_wh_2","eta", 50,-3,3), "filtered_eta_wh_2")
# histo_etaStation_wh2 = df.Histo1D(("histo_etaStation_wh2","eta", 50,-3,3), "filtered_eta_wh2")


# # wheel 2
# df = df.Define("filtered_zPhys_wh2_st1","L1Phase2MuDTThDigi_zPhys[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)]")  
# df = df.Define("filtered_zCMSSW_wh2_st1","(L1Phase2MuDTThDigiExt_zCMSSW[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)]) * %f" %scalez)
# df = df.Define("filtered_kPhys_wh2_st1","(L1Phase2MuDTThDigi_kPhys[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)])")
# df = df.Define("filtered_kCMSSW_wh2_st1","(L1Phase2MuDTThDigiExt_kCMSSW[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)]) * %f" %scalek)
# df = df.Define("filtered_theta_wh2_st1","(L1Phase2MuDTThDigi_theta[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)])")
# df = df.Define("filtered_thetaCMSSW_wh2_st1","(L1Phase2MuDTThDigiExt_thetaCMSSW[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)])")
# df = df.Define("filtered_eta_wh2_st1","(L1Phase2MuDTThDigi_eta[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)])")
# df = df.Define("filtered_etaCMSSW_wh2_st1","(L1Phase2MuDTThDigiExt_etaCMSSW[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)])")

# # 1D histos for k (we know from histos k - kCMSSW that coordinate z is okay but there is disagreement between coordinates k and kCMSSW. Also, coordinates theta and eta are
# # obtained from k)
# # Crear histogramas individuales
# histo1d_kPhys_wh2_st1 = df.Histo1D(("histo_kPhys", "k (phys)", 50, -2, 2), "filtered_kPhys_wh2_st1")
# histo1d_kCMSSW_wh2_st1 = df.Histo1D(("histo_kCMSSW", "kCMSSW", 50, -2, 2), "filtered_kCMSSW_wh2_st1")

# # 2D histos
# histo_zPhys_wh2_st1=df.Histo2D(("histo_zPhys_wh2_st1","z vs zCMSSW",50,300,750,50,300,750),"filtered_zPhys_wh2_st1","filtered_zCMSSW_wh2_st1") 
# histo_kPhys_wh2_st1=df.Histo2D(("histo_kPhys_wh2_st1","k vs kCMSSW",50,-1,2,50,-1,2),"filtered_kPhys_wh2_st1","filtered_kCMSSW_wh2_st1")
# histo_theta_wh2_st1=df.Histo2D(("histo_theta_wh2_st1","theta vs thetaCMSSW",50,0,2,50,0,2),"filtered_theta_wh2_st1","filtered_thetaCMSSW_wh2_st1")
# histo_eta_wh2_st1=df.Histo2D(("histo_eta_wh2_st1","eta vs etaCMSSW",50,0,1.4,50,0,1.4),"filtered_eta_wh2_st1","filtered_etaCMSSW_wh2_st1")

# c6=TCanvas("c6","c",800,600)
# c6.Divide(2,2)
# c6.cd(1)
# histo_kStation_wh_2.Draw()
# histo_kStation_wh_2.SetXTitle("k (phys)")
# histo_kStation_wh_2.SetLineColor(ROOT.kBlack)
# c6.cd(2)
# histo_zStation_wh_2.Draw()
# histo_zStation_wh_2.SetXTitle("z (phys)")
# histo_zStation_wh_2.SetLineColor(ROOT.kBlack)
# c6.cd(3)
# histo_etaStation_wh_2.Draw()
# histo_etaStation_wh_2.SetXTitle("eta")
# histo_etaStation_wh2.SetLineColor(ROOT.kBlack)
# c6.cd(4)
# histo_thetaStation_wh_2.Draw()
# histo_thetaStation_wh_2.SetXTitle("theta")
# histo_thetaStation_wh_2.SetLineColor(ROOT.kBlack)
# # c6.SaveAs("histo_wh_2_phiFilter.png")

# c7=TCanvas("c7","c",800,600)
# c7.Divide(2,2)
# c7.cd(1)
# histo_kStation_wh2.Draw()
# histo_kStation_wh2.SetXTitle("k (phys)")
# histo_kStation_wh2.SetLineColor(ROOT.kBlack)
# c7.cd(2)
# histo_zStation_wh2.Draw()
# histo_zStation_wh2.SetXTitle("z (phys)")
# histo_zStation_wh2.SetLineColor(ROOT.kBlack)
# c7.cd(3)
# histo_etaStation_wh2.Draw()
# histo_etaStation_wh2.SetXTitle("eta")
# histo_etaStation_wh2.SetLineColor(ROOT.kBlack)
# c7.cd(4)
# histo_thetaStation_wh2.Draw()
# histo_thetaStation_wh2.SetXTitle("theta")
# histo_thetaStation_wh2.SetLineColor(ROOT.kBlack)
# # c7.SaveAs("histo_wh2_phiFilter.png")

# can2D_1=TCanvas("can2D_1","c2",800,600)
# histo_zPhys_wh2_st1.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
# histo_zPhys_wh2_st1.SetYTitle("zCMSSW (phys)")
# histo_zPhys_wh2_st1.SetXTitle("z (phys)")
# # can2D_1.SaveAs("histo_z_wh2_st1.png")   

# histo_kPhys_wh2_st1.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
# histo_kPhys_wh2_st1.SetYTitle("kCMSSW (phys)")
# histo_kPhys_wh2_st1.SetXTitle("k (phys)")
# # can2D_1.SaveAs("histo_k_wh2_st1.png")   

# histo_theta_wh2_st1.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
# histo_theta_wh2_st1.SetYTitle("thetaCMSSW (phys)")
# histo_theta_wh2_st1.SetXTitle("theta (phys)")
# # can2D_1.SaveAs("histo_theta_wh2_st1.png")   

# histo_eta_wh2_st1.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
# histo_eta_wh2_st1.SetYTitle("etaCMSSW (phys)")
# histo_eta_wh2_st1.SetXTitle("eta (phys)")
# # can2D_1.SaveAs("histo_eta_wh2_st1.png")   

# # Crear un canvas para dibujar
# c8 = ROOT.TCanvas("c8", "c8", 800, 600)
# histo1d_kPhys_wh2_st1.SetLineColor(ROOT.kRed)  # Color rojo para kPhys
# histo1d_kPhys_wh2_st1.SetMaximum(histo1d_kCMSSW_wh2_st1.GetMaximum() * 1.3)  # Ajustar el rango del eje y
# histo1d_kPhys_wh2_st1.SetXTitle("k (phys)")
# histo1d_kPhys_wh2_st1.Draw()
# histo1d_kCMSSW_wh2_st1.SetLineColor(ROOT.kBlue)  # Color azul para kCMSSW
# histo1d_kCMSSW_wh2_st1.Draw("same")
# legend = ROOT.TLegend(0.75, 0.75, 0.9, 0.9)
# legend.AddEntry(histo1d_kPhys_wh2_st1.GetValue(), "k", "l")
# legend.AddEntry(histo1d_kCMSSW_wh2_st1.GetValue(), "kCMSSW", "l")
# legend.Draw()
# # c8.SaveAs("histo_kkCMSSW_wh2_st1.png")

# # wh = -2
# histo_zStation_filtered={}
# histo_kStation_filtered={}
# histo_etaStation_filtered={}
# histo_thetaStation_filtered={}

# #wh = 2
# histo_zStation2_filtered={}
# histo_kStation2_filtered={}
# histo_etaStation2_filtered={}
# histo_thetaStation2_filtered={}

# # loop for the comparison of stations
# namesStations=["MB1","MB2","MB3","MB4"]
# colorsStations=[ROOT.kRed,ROOT.kMagenta,ROOT.kBlue,ROOT.kTeal]

# for i,stNumber in enumerate(namesStations): 
#   station = i+1

# # al hacer "filtered_zPhys_" + wheelNumber tendremos, para la rueda -2: "filtered_zPhys_M2". Al hacer 
# # L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == %d] tendremos la variable zPhys para aquellos muones que cumplen 
# # whNum = cierto valor. %d se utiliza para números enteros, %f para flotantes y %s para texto.
#   df = df.Define("filtered_zStation_" + stNumber, "L1Phase2MuDTThDigi_zPhys[(L1Phase2MuDTThDigi_whNum == -2) && (L1Phase2MuDTThDigi_stNum == %d)]" % station)
#   df = df.Define("filtered_kStation_" + stNumber, "L1Phase2MuDTThDigi_kPhys[(L1Phase2MuDTThDigi_whNum == -2) && (L1Phase2MuDTThDigi_stNum == %d)]" % station)
#   df = df.Define("filtered_thetaStation_" + stNumber, "L1Phase2MuDTThDigi_theta[(L1Phase2MuDTThDigi_whNum == -2) && (L1Phase2MuDTThDigi_stNum == %d)]" % station)
#   df = df.Define("filtered_etaStation_" + stNumber, "L1Phase2MuDTThDigi_eta[(L1Phase2MuDTThDigi_whNum == -2) && (L1Phase2MuDTThDigi_stNum == %d)]" % station)
#   df = df.Define("filtered_zStation2_" + stNumber, "L1Phase2MuDTThDigi_zPhys[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == %d)]" % station)
#   df = df.Define("filtered_kStation2_" + stNumber, "L1Phase2MuDTThDigi_kPhys[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == %d)]" % station)
#   df = df.Define("filtered_thetaStation2_" + stNumber, "L1Phase2MuDTThDigi_theta[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == %d)]" % station)
#   df = df.Define("filtered_etaStation2_" + stNumber, "L1Phase2MuDTThDigi_eta[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == %d)]" % station)
 
# # en python con ROOT puedo utilizar un diccionario para almacenar histogramas indexados con nombres
#   histo_zStation_filtered[stNumber]=df.Histo1D(("histo_zStation_filt" +stNumber,"z (phys)",50,-750,0),"filtered_zStation_"+stNumber)
#   histo_zStation2_filtered[stNumber]=df.Histo1D(("histo_zStation2_filt" +stNumber,"z (phys)",50,0,750),"filtered_zStation2_"+stNumber)
#   histo_kStation_filtered[stNumber]=df.Histo1D(("histo_kStation_filt" +stNumber,"k (phys)",50,-2,2),"filtered_kStation_"+stNumber)
#   histo_kStation2_filtered[stNumber]=df.Histo1D(("histo_kStation2_filt" +stNumber,"k (phys)",50,-2,2),"filtered_kStation2_"+stNumber)
#   histo_thetaStation_filtered[stNumber]=df.Histo1D(("histo_thetaStation_filt" +stNumber,"theta",50,-3.2,3.2),"filtered_thetaStation_"+stNumber)
#   histo_thetaStation2_filtered[stNumber]=df.Histo1D(("histo_thetaStation2_filt" +stNumber,"theta",50,-3.2,3.2),"filtered_thetaStation2_"+stNumber) 
#   histo_etaStation_filtered[stNumber]=df.Histo1D(("histo_etaStation_filt" +stNumber,"eta",50,-3,3),"filtered_etaStation_"+stNumber)
#   histo_etaStation2_filtered[stNumber]=df.Histo1D(("histo_etaStation2_filt" +stNumber,"eta",50,-3,3),"filtered_etaStation2_"+stNumber)

#   c6.cd(1)
#   histo_kStation_filtered[stNumber].SetLineColor(colorsStations[i])
#   histo_kStation_filtered[stNumber].Draw("same")
#   c6.cd(2)
#   histo_zStation_filtered[stNumber].SetLineColor(colorsStations[i])
#   histo_zStation_filtered[stNumber].Draw("same")
#   c6.cd(3)
#   histo_etaStation_filtered[stNumber].SetLineColor(colorsStations[i])
#   histo_etaStation_filtered[stNumber].Draw("same")
#   c6.cd(4) 
#   histo_thetaStation_filtered[stNumber].SetLineColor(colorsStations[i])
#   histo_thetaStation_filtered[stNumber].Draw("same")

#   c7.cd(1)
#   histo_kStation2_filtered[stNumber].SetLineColor(colorsStations[i])
#   histo_kStation2_filtered[stNumber].Draw("same")
#   c7.cd(2)
#   histo_zStation2_filtered[stNumber].SetLineColor(colorsStations[i])
#   histo_zStation2_filtered[stNumber].Draw("same")
#   c7.cd(3)
#   histo_etaStation2_filtered[stNumber].SetLineColor(colorsStations[i])
#   histo_etaStation2_filtered[stNumber].Draw("same")
#   c7.cd(4) 
#   histo_thetaStation2_filtered[stNumber].SetLineColor(colorsStations[i])
#   histo_thetaStation2_filtered[stNumber].Draw("same")

# # c6.SaveAs("histo_comparisonStations_wh_2_phiFilter.png")
# # c7.SaveAs("histo_comparisonStations_wh2_phiFilter.png")

# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# eta from LUT study
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# We are going to create histograms like the ones comparing k and kCMSSW but for eta, etaLUT and etaCMSSW. We will look at every 
# wheel separately first and then maybe compare stations
# We are going to create histograms like the ones comparing k and kCMSSW but for eta, etaLUT and etaCMSSW. We will look at every 
# wheel separately first and then maybe compare stations

# for wheels +-2 we need to separate station 1 (overlap region)
df = df.Define("filtered_eta_wh2", "L1Phase2MuDTThDigi_eta[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum != 1)]")
df = df.Define("filtered_etaCMSSW_wh2", "L1Phase2MuDTThDigiExt_etaCMSSW[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum != 1)]")
df = df.Define("filtered_etaLUT_wh2", "L1Phase2MuDTThDigi_etaLUT[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum != 1)]")

histo_eta_wh2 = df.Histo1D(("histo_eta", "eta", 50, -3, 3), "filtered_eta_wh2")
histo_etaLUT_wh2 = df.Histo1D(("histo_etaLUT", "etaLUT", 50, -3, 3), "filtered_etaLUT_wh2")
histo_etaCMSSW_wh2 = df.Histo1D(("histo_etaCMSSW", "etaCMSSW", 50, -3, 3), "filtered_etaCMSSW_wh2")

c9 = ROOT.TCanvas("c9", "c9", 800, 600)
histo_eta_wh2.SetLineColor(ROOT.kRed)  # Color rojo para eta
histo_eta_wh2.SetMaximum(histo_etaLUT_wh2.GetMaximum() * 1.3)  # Ajustar el rango del eje y
histo_eta_wh2.SetXTitle("eta")
histo_eta_wh2.Draw()
histo_etaCMSSW_wh2.SetLineColor(ROOT.kMagenta)  # Color verde para etaCMSSW
histo_etaCMSSW_wh2.Draw("same")
histo_etaLUT_wh2.SetLineColor(ROOT.kBlue)  # Color azul para etaLUT
histo_etaLUT_wh2.Draw("same")
legend = ROOT.TLegend(0.75, 0.75, 0.9, 0.9)
legend.AddEntry(histo_eta_wh2.GetValue(), "eta", "l")
legend.AddEntry(histo_etaLUT_wh2.GetValue(), "eta (LUT)", "l")
legend.AddEntry(histo_etaCMSSW_wh2.GetValue(), "eta (CMSSW)", "l")
legend.SetHeader("Wheel 2")
legend.Draw()
#c9.SaveAs("histo_comparisonEta_wh2_noPU.png")

# We are now drawing eta - etaLUT
df = df.Define("etaLut_comparison", "L1Phase2MuDTThDigi_eta - L1Phase2MuDTThDigi_etaLUT")
df = df.Define("etaLut_comparison_wh_2", "etaLut_comparison[(L1Phase2MuDTThDigi_whNum == -2) && (L1Phase2MuDTThDigi_stNum != 1)]")
df = df.Define("etaLut_comparison_wh2", "etaLut_comparison[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum != 1)]")
df = df.Define("etaLut_comparison_wh_2_overlap", "etaLut_comparison[(L1Phase2MuDTThDigi_whNum == -2) && (L1Phase2MuDTThDigi_stNum == 1)]")
df = df.Define("etaLut_comparison_wh2_overlap", "etaLut_comparison[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)]")
df = df.Define("etaLut_comparison_wh_1","etaLut_comparison[L1Phase2MuDTThDigi_whNum == -1]")
df = df.Define("etaLut_comparison_wh1","etaLut_comparison[L1Phase2MuDTThDigi_whNum == 1]")
df = df.Define("etaLut_comparison_wh0","etaLut_comparison[L1Phase2MuDTThDigi_whNum == 0]")

histo_etaLUT_comparison = df.Histo1D(("histo_etaLUT_comparison", "eta - etaLUT", 50, -3, 3), "etaLut_comparison")
histo_etaLUT_comparison_wh_2 = df.Histo1D(("histo_etaLUT_comparison_wh_2", "eta - etaLUT (wheel -2)", 50, -3, 3), "etaLut_comparison_wh_2")
histo_etaLUT_comparison_wh_1 = df.Histo1D(("histo_etaLUT_comparison_wh_1", "eta - etaLUT (wheel -1)", 50, -3, 3), "etaLut_comparison_wh_1")
histo_etaLUT_comparison_wh0 = df.Histo1D(("histo_etaLUT_comparison_wh0", "eta - etaLUT (wheel 0)", 50, -3, 3), "etaLut_comparison_wh0")
histo_etaLUT_comparison_wh1 = df.Histo1D(("histo_etaLUT_comparison_wh1", "eta - etaLUT (wheel 1)", 50, -3, 3), "etaLut_comparison_wh1")
histo_etaLUT_comparison_wh2 = df.Histo1D(("histo_etaLUT_comparison_wh2", "eta - etaLUT (wheel 2)", 50, -3, 3), "etaLut_comparison_wh2")

c10 = ROOT.TCanvas("c10", "c10", 800, 500)
c10.Divide(3, 2)
c10.cd(1)
histo_etaLUT_comparison.SetXTitle("eta - etaLUT")
histo_etaLUT_comparison.Draw()
c10.cd(2)
histo_etaLUT_comparison_wh_2.SetXTitle("eta - etaLUT")
histo_etaLUT_comparison_wh_2.Draw()
c10.cd(3)
histo_etaLUT_comparison_wh_1.SetXTitle("eta - etaLUT")
histo_etaLUT_comparison_wh_1.Draw()
c10.cd(4)
histo_etaLUT_comparison_wh0.SetXTitle("eta - etaLUT")
histo_etaLUT_comparison_wh0.Draw()
c10.cd(5)
histo_etaLUT_comparison_wh1.SetXTitle("eta - etaLUT")
histo_etaLUT_comparison_wh1.Draw()
c10.cd(6)
histo_etaLUT_comparison_wh2.SetXTitle("eta - etaLUT")
histo_etaLUT_comparison_wh2.Draw()
# c10.SaveAs("histo_etaLUTdif_displaced.png")


df = df.Define("filtered_etaLUT_overlap", "L1Phase2MuDTThDigi_etaLUT[(L1Phase2MuDTThDigi_whNum == 2) && (L1Phase2MuDTThDigi_stNum == 1)]")

# We will now draw 2D histos: eta-etaLUT vs etaLUT per wheel 
histo2D_etaLUT_comparison_wh2 = df.Histo2D(("histo2D_etaLUT_comparison_wh2", "(eta - etaLUT) vs etaLUT [wheel 2]", 70, 0.4, 1.4, 70, -1.2, 1.2), "filtered_etaLUT_wh2", "etaLut_comparison_wh2")
can2D_2=TCanvas("can2D_2","c2",800,600)
histo2D_etaLUT_comparison_wh2.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
histo2D_etaLUT_comparison_wh2.SetYTitle("eta - etaLUT")
histo2D_etaLUT_comparison_wh2.SetXTitle("etaLUT")
#can2D_2.SaveAs("histo2D_etaLUTdif_wh2_noPU.png")   

# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# phi-theta matching study
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# First we will draw in one canvas the coordinates z, k, eta and theta for events with th_option = 1,2,3,4 per wheel. The
# th_quality will be fixed to 2 (default). Then we will do the same for th_quality = 1,2,5 an th_option = 1 (default).
# file = TFile('output_Phase2_etaLUT_200pu.root') . Parameters: th_option = cms.int32(1); th_quality = cms.int32(2)
# file2 = TFile('output_Phase2_etaLUT_200pu2.root') # Parameters: th_option = cms.int32(2); th_quality = cms.int32(2) 
# file3 = TFile('output_Phase2_etaLUT_200pu3.root') # Parameters: th_option = cms.int32(3); th_quality = cms.int32(2)
# file4 = TFile('output_Phase2_etaLUT_200pu4.root') # Parameters: th_option = cms.int32(4); th_quality = cms.int32(2)

# tree2 = file2.Get("Events")
# tree3 = file3.Get("Events")
# tree4 = file4.Get("Events")

# events2 = tree2.GetEntries()
# events3 = tree3.GetEntries()
# events4 = tree4.GetEntries()

# df2 = ROOT.RDataFrame("Events", file2)
# df3 = ROOT.RDataFrame("Events", file3)
# df4 = ROOT.RDataFrame("Events", file4)

# Define the new branches
# df2=df2.Define("L1Phase2MuDTThDigi_zPhys","L1Phase2MuDTThDigi_z* %f" %scalez)
# df3=df3.Define("L1Phase2MuDTThDigi_zPhys","L1Phase2MuDTThDigi_z* %f" %scalez)
# df4=df4.Define("L1Phase2MuDTThDigi_zPhys","L1Phase2MuDTThDigi_z* %f" %scalez)

# df2=df2.Define("L1Phase2MuDTThDigi_kPhys","L1Phase2MuDTThDigi_k* %f" %scalek)
# df3=df3.Define("L1Phase2MuDTThDigi_kPhys","L1Phase2MuDTThDigi_k* %f" %scalek)
# df4=df4.Define("L1Phase2MuDTThDigi_kPhys","L1Phase2MuDTThDigi_k* %f" %scalek)

# df2=df2.Define("L1Phase2MuDTThDigi_theta","atan(1./L1Phase2MuDTThDigi_kPhys)")
# df3=df3.Define("L1Phase2MuDTThDigi_theta","atan(1./L1Phase2MuDTThDigi_kPhys)")
# df4=df4.Define("L1Phase2MuDTThDigi_theta","atan(1./L1Phase2MuDTThDigi_kPhys)")

# df2=df2.Define("L1Phase2MuDTThDigi_eta","-pow(-1,(L1Phase2MuDTThDigi_z<0))*log( abs(tan(L1Phase2MuDTThDigi_theta/2) ))")
# df3=df3.Define("L1Phase2MuDTThDigi_eta","-pow(-1,(L1Phase2MuDTThDigi_z<0))*log( abs(tan(L1Phase2MuDTThDigi_theta/2) ))")
# df4=df4.Define("L1Phase2MuDTThDigi_eta","-pow(-1,(L1Phase2MuDTThDigi_z<0))*log( abs(tan(L1Phase2MuDTThDigi_theta/2) ))")

# Define the branches for the filtered data
# df = df.Define("filtered_zMatch_wh_2", "L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == -2]")
# df2 = df2.Define("filtered_zMatch_wh_2", "L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == -2]")
# df3 = df3.Define("filtered_zMatch_wh_2", "L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == -2]")
# df4 = df4.Define("filtered_zMatch_wh_2", "L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == -2]")

# df = df.Define("filtered_kMatch_wh_2", "L1Phase2MuDTThDigi_kPhys[L1Phase2MuDTThDigi_whNum == -2]")
# df2 = df2.Define("filtered_kMatch_wh_2", "L1Phase2MuDTThDigi_kPhys[L1Phase2MuDTThDigi_whNum == -2]")
# df3 = df3.Define("filtered_kMatch_wh_2", "L1Phase2MuDTThDigi_kPhys[L1Phase2MuDTThDigi_whNum == -2]")
# df4 = df4.Define("filtered_kMatch_wh_2", "L1Phase2MuDTThDigi_kPhys[L1Phase2MuDTThDigi_whNum == -2]")

# df = df.Define("filtered_thetaMatch_wh_2", "L1Phase2MuDTThDigi_theta[L1Phase2MuDTThDigi_whNum == -2]")
# df2 = df2.Define("filtered_thetaMatch_wh_2", "L1Phase2MuDTThDigi_theta[L1Phase2MuDTThDigi_whNum == -2]")
# df3 = df3.Define("filtered_thetaMatch_wh_2", "L1Phase2MuDTThDigi_theta[L1Phase2MuDTThDigi_whNum == -2]")
# df4 = df4.Define("filtered_thetaMatch_wh_2", "L1Phase2MuDTThDigi_theta[L1Phase2MuDTThDigi_whNum == -2]")

# df = df.Define("filtered_etaMatch_wh_2", "L1Phase2MuDTThDigi_eta[L1Phase2MuDTThDigi_whNum == -2]")
# df2 = df2.Define("filtered_etaMatch_wh_2", "L1Phase2MuDTThDigi_eta[L1Phase2MuDTThDigi_whNum == -2]")
# df3 = df3.Define("filtered_etaMatch_wh_2", "L1Phase2MuDTThDigi_eta[L1Phase2MuDTThDigi_whNum == -2]")
# df4 = df4.Define("filtered_etaMatch_wh_2", "L1Phase2MuDTThDigi_eta[L1Phase2MuDTThDigi_whNum == -2]")

# Define the histograms
# histo_zMatch=df.Histo1D(("histo_zMatch","z (Phys)",50,-750,750),"filtered_zMatch_wh_2")
# histo_zMatch2=df2.Histo1D(("histo_zMatch","z (Phys)",50,-750,750),"filtered_zMatch_wh_2")
# histo_zMatch3=df3.Histo1D(("histo_zMatch","z (Phys)",50,-750,750),"filtered_zMatch_wh_2")
# histo_zMatch4=df4.Histo1D(("histo_zMatch","z (Phys)",50,-750,750),"filtered_zMatch_wh_2")

# histo_kMatch=df.Histo1D(("histo_kMatch","k (Phys)",40,-2,2),"filtered_kMatch_wh_2")
# histo_kMatch2=df2.Histo1D(("histo_kMatch","k (Phys)",40,-2,2),"filtered_kMatch_wh_2")
# histo_kMatch3=df3.Histo1D(("histo_kMatch","k (Phys)",40,-2,2),"filtered_kMatch_wh_2")
# histo_kMatch4=df4.Histo1D(("histo_kMatch","k (Phys)",40,-2,2),"filtered_kMatch_wh_2")

# histo_thetaMatch=df.Histo1D(("histo_thetaMatch","theta (Phys)",40,-3.2,3.2),"filtered_thetaMatch_wh_2")
# histo_thetaMatch2=df2.Histo1D(("histo_thetaMatch","theta (Phys)",40,-3.2,3.2),"filtered_thetaMatch_wh_2")
# histo_thetaMatch3=df3.Histo1D(("histo_thetaMatch","theta (Phys)",40,-3.2,3.2),"filtered_thetaMatch_wh_2")
# histo_thetaMatch4=df4.Histo1D(("histo_thetaMatch","theta (Phys)",40,-3.2,3.2),"filtered_thetaMatch_wh_2")

# histo_etaMatch=df.Histo1D(("histo_etaMatch","eta (Phys)",40,-3,3),"filtered_etaMatch_wh_2")
# histo_etaMatch2=df2.Histo1D(("histo_etaMatch","eta (Phys)",40,-3,3),"filtered_etaMatch_wh_2")
# histo_etaMatch3=df3.Histo1D(("histo_etaMatch","eta (Phys)",40,-3,3),"filtered_etaMatch_wh_2")
# histo_etaMatch4=df4.Histo1D(("histo_etaMatch","eta (Phys)",40,-3,3),"filtered_etaMatch_wh_2")

# Create the canvas
# c11 = ROOT.TCanvas("c10", "c10", 800, 600)
# c11.Divide(2, 2)
# c11.cd(1)
# histo_zMatch.Draw()
# histo_zMatch.SetXTitle("z (Phys)")
# histo_zMatch.SetLineColor(ROOT.kBlack)
# histo_zMatch2.SetLineColor(ROOT.kRed)
# histo_zMatch2.Draw("same")
# histo_zMatch3.SetLineColor(ROOT.kBlue)
# histo_zMatch3.Draw("same")
# histo_zMatch4.SetLineColor(ROOT.kMagenta)
# histo_zMatch4.Draw("same")
# histo_zMatch.SetMaximum(histo_zMatch4.GetMaximum() * 1.3)
# legend = ROOT.TLegend(0.58, 0.55, 0.9, 0.9)
# legend.AddEntry(histo_zMatch.GetValue(), "th_option = 1", "l")
# legend.AddEntry(histo_zMatch2.GetValue(), "th_option = 2", "l")
# legend.AddEntry(histo_zMatch3.GetValue(), "th_option = 3", "l")
# legend.AddEntry(histo_zMatch4.GetValue(), "th_option = 4", "l")
# legend.SetHeader("Wheel -2")
# legend.Draw()
# c11.cd(2)
# histo_kMatch.Draw()
# histo_kMatch.SetXTitle("k (Phys)")
# histo_kMatch.SetLineColor(ROOT.kBlack)
# histo_kMatch2.SetLineColor(ROOT.kRed)
# histo_kMatch2.Draw("same")
# histo_kMatch3.SetLineColor(ROOT.kBlue)
# histo_kMatch3.Draw("same")
# histo_kMatch4.SetLineColor(ROOT.kMagenta)
# histo_kMatch4.Draw("same")
# histo_kMatch.SetMaximum(histo_kMatch4.GetMaximum() * 1.3)
# c11.cd(3)
# histo_etaMatch.Draw()
# histo_etaMatch.SetXTitle("eta")
# histo_etaMatch.SetLineColor(ROOT.kBlack)
# histo_etaMatch2.SetLineColor(ROOT.kRed)
# histo_etaMatch2.Draw("same")
# histo_etaMatch3.SetLineColor(ROOT.kBlue)
# histo_etaMatch3.Draw("same")
# histo_etaMatch4.SetLineColor(ROOT.kMagenta)
# histo_etaMatch4.Draw("same")
# histo_etaMatch.SetMaximum(histo_etaMatch4.GetMaximum() * 1.3)
# c11.cd(4)
# histo_thetaMatch.Draw()
# histo_thetaMatch.SetXTitle("eta")
# histo_thetaMatch.SetLineColor(ROOT.kBlack)
# histo_thetaMatch2.SetLineColor(ROOT.kRed)
# histo_thetaMatch2.Draw("same")
# histo_thetaMatch3.SetLineColor(ROOT.kBlue)
# histo_thetaMatch3.Draw("same")
# histo_thetaMatch4.SetLineColor(ROOT.kMagenta)
# histo_thetaMatch4.Draw("same")
# histo_thetaMatch.SetMaximum(histo_thetaMatch4.GetMaximum() * 1.3)
# c11.SaveAs("histo_phiThetaMatching_wh_2.png")

# varying quality option
# fileQ1 = TFile('output_Phase2_etaLUT_200puq1.root') # Parameters: th_option = cms.int32(1); th_quality = cms.int32(1) 
# fileQ5 = TFile('output_Phase2_etaLUT_200puq5.root') # Parameters: th_option = cms.int32(1); th_quality = cms.int32(5)

# treeQ1 = fileQ1.Get("Events")
# treeQ5 = fileQ5.Get("Events")

# eventsQ1 = treeQ1.GetEntries()
# eventsQ5 = treeQ5.GetEntries()

# dfQ1 = ROOT.RDataFrame("Events", fileQ1)
# dfQ5 = ROOT.RDataFrame("Events", fileQ5)

# Define the new branches
# dfQ1=dfQ1.Define("L1Phase2MuDTThDigi_zPhys","L1Phase2MuDTThDigi_z* %f" %scalez)
# dfQ5=dfQ5.Define("L1Phase2MuDTThDigi_zPhys","L1Phase2MuDTThDigi_z* %f" %scalez)

# dfQ1=dfQ1.Define("L1Phase2MuDTThDigi_kPhys","L1Phase2MuDTThDigi_k* %f" %scalek)
# dfQ5=dfQ5.Define("L1Phase2MuDTThDigi_kPhys","L1Phase2MuDTThDigi_k* %f" %scalek)

# dfQ1=dfQ1.Define("L1Phase2MuDTThDigi_theta","atan(1./L1Phase2MuDTThDigi_kPhys)")
# dfQ5=dfQ5.Define("L1Phase2MuDTThDigi_theta","atan(1./L1Phase2MuDTThDigi_kPhys)")

# dfQ1=dfQ1.Define("L1Phase2MuDTThDigi_eta","-pow(-1,(L1Phase2MuDTThDigi_z<0))*log( abs(tan(L1Phase2MuDTThDigi_theta/2) ))")
# dfQ5=dfQ5.Define("L1Phase2MuDTThDigi_eta","-pow(-1,(L1Phase2MuDTThDigi_z<0))*log( abs(tan(L1Phase2MuDTThDigi_theta/2) ))")

# Define the branches for the filtered data
# df = df.Define("filtered_zQMatch_wh_2", "L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == -2]")
# dfQ1 = dfQ1.Define("filtered_zQMatch_wh_2", "L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == -2]")
# dfQ5 = dfQ5.Define("filtered_zQMatch_wh_2", "L1Phase2MuDTThDigi_zPhys[L1Phase2MuDTThDigi_whNum == -2]")

# df = df.Define("filtered_kQMatch_wh_2", "L1Phase2MuDTThDigi_kPhys[L1Phase2MuDTThDigi_whNum == -2]")
# dfQ1 = dfQ1.Define("filtered_kQMatch_wh_2", "L1Phase2MuDTThDigi_kPhys[L1Phase2MuDTThDigi_whNum == -2]")
# dfQ5 = dfQ5.Define("filtered_kQMatch_wh_2", "L1Phase2MuDTThDigi_kPhys[L1Phase2MuDTThDigi_whNum == -2]")

# df = df.Define("filtered_thetaQMatch_wh_2", "L1Phase2MuDTThDigi_theta[L1Phase2MuDTThDigi_whNum == -2]")
# dfQ1 = dfQ1.Define("filtered_thetaQMatch_wh_2", "L1Phase2MuDTThDigi_theta[L1Phase2MuDTThDigi_whNum == -2]")
# dfQ5 = dfQ5.Define("filtered_thetaQMatch_wh_2", "L1Phase2MuDTThDigi_theta[L1Phase2MuDTThDigi_whNum == -2]")

# df = df.Define("filtered_etaQMatch_wh_2", "L1Phase2MuDTThDigi_eta[L1Phase2MuDTThDigi_whNum == -2]")
# dfQ1 = dfQ1.Define("filtered_etaQMatch_wh_2", "L1Phase2MuDTThDigi_eta[L1Phase2MuDTThDigi_whNum == -2]")
# dfQ5 = dfQ5.Define("filtered_etaQMatch_wh_2", "L1Phase2MuDTThDigi_eta[L1Phase2MuDTThDigi_whNum == -2]")

# Define the histograms
# histo_zQMatch=df.Histo1D(("histo_zQMatch","z (Phys)",50,-750,750),"filtered_zQMatch_wh_2")
# histo_zQMatchQ1=dfQ1.Histo1D(("histo_zQMatch","z (Phys)",50,-750,750),"filtered_zQMatch_wh_2")
# histo_zQMatchQ5=dfQ5.Histo1D(("histo_zQMatch","z (Phys)",50,-750,750),"filtered_zQMatch_wh_2")

# histo_kQMatch=df.Histo1D(("histo_kQMatch","k (Phys)",40,-2,2),"filtered_kQMatch_wh_2")
# histo_kQMatchQ1=dfQ1.Histo1D(("histo_kQMatch","k (Phys)",40,-2,2),"filtered_kQMatch_wh_2")
# histo_kQMatchQ5=dfQ5.Histo1D(("histo_kQMatch","k (Phys)",40,-2,2),"filtered_kQMatch_wh_2")

# histo_thetaQMatch=df.Histo1D(("histo_thetaQMatch","theta (Phys)",40,-3.2,3.2),"filtered_thetaQMatch_wh_2")
# histo_thetaQMatchQ1=dfQ1.Histo1D(("histo_thetaQMatch","theta (Phys)",40,-3.2,3.2),"filtered_thetaQMatch_wh_2")
# histo_thetaQMatchQ5=dfQ5.Histo1D(("histo_thetaQMatch","theta (Phys)",40,-3.2,3.2),"filtered_thetaQMatch_wh_2")

# histo_etaQMatch=df.Histo1D(("histo_etaQMatch","eta (Phys)",40,-3,3),"filtered_etaQMatch_wh_2")
# histo_etaQMatchQ1=dfQ1.Histo1D(("histo_etaQMatch","eta (Phys)",40,-3,3),"filtered_etaQMatch_wh_2")
# histo_etaQMatchQ5=dfQ5.Histo1D(("histo_etaQMatch","eta (Phys)",40,-3,3),"filtered_etaQMatch_wh_2")

# Create the canvas
# c12 = ROOT.TCanvas("c11", "c11", 800, 600)
# c12.Divide(2, 2)
# c12.cd(1)
# histo_zQMatch.Draw()
# histo_zQMatch.SetXTitle("z (Phys)")
# histo_zQMatch.SetLineColor(ROOT.kBlack)
# histo_zQMatchQ1.SetLineColor(ROOT.kRed)
# histo_zQMatchQ1.Draw("same")
# histo_zQMatchQ5.SetLineColor(ROOT.kBlue)
# histo_zQMatchQ5.Draw("same")
# histo_zQMatch.SetMaximum(histo_zQMatchQ1.GetMaximum() * 1.3)
# legend = ROOT.TLegend(0.58, 0.55, 0.9, 0.9)
# legend.AddEntry(histo_zQMatch.GetValue(), "th_quality = 2", "l")
# legend.AddEntry(histo_zQMatchQ1.GetValue(), "th_quality = 1", "l")
# legend.AddEntry(histo_zQMatchQ5.GetValue(), "th_quality = 5", "l")
# legend.SetHeader("Wheel -2")
# legend.Draw()
# c12.cd(2)
# histo_kQMatch.Draw()
# histo_kQMatch.SetXTitle("k (Phys)")
# histo_kQMatch.SetLineColor(ROOT.kBlack)
# histo_kQMatchQ1.SetLineColor(ROOT.kRed)
# histo_kQMatchQ1.Draw("same")
# histo_kQMatchQ5.SetLineColor(ROOT.kBlue)
# histo_kQMatchQ5.Draw("same")
# histo_kQMatch.SetMaximum(histo_kQMatchQ1.GetMaximum() * 1.3)
# c12.cd(3)
# histo_etaQMatch.Draw()
# histo_etaQMatch.SetXTitle("eta")
# histo_etaQMatch.SetLineColor(ROOT.kBlack)
# histo_etaQMatchQ1.SetLineColor(ROOT.kRed)
# histo_etaQMatchQ1.Draw("same")
# histo_etaQMatchQ5.SetLineColor(ROOT.kBlue)
# histo_etaQMatchQ5.Draw("same")
# histo_etaQMatch.SetMaximum(histo_etaQMatchQ1.GetMaximum() * 1.3)
# c12.cd(4)
# histo_thetaQMatch.Draw()
# histo_thetaQMatch.SetXTitle("eta")
# histo_thetaQMatch.SetLineColor(ROOT.kBlack)
# histo_thetaQMatchQ1.SetLineColor(ROOT.kRed)
# histo_thetaQMatchQ1.Draw("same")
# histo_thetaQMatchQ5.SetLineColor(ROOT.kBlue)
# histo_thetaQMatchQ5.Draw("same")
# histo_thetaQMatch.SetMaximum(histo_thetaQMatchQ1.GetMaximum() * 1.3)
# c12.SaveAs("histo_phiThetaQMatching_wh_2.png")

# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# theta TP match with GEN muon
# ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# Define the variables we want to plot
nGenMuons = std.vector('int')()  # Vector dinámico
nTPmatched = std.vector('int')()  
nTPunmatched = std.vector('int')()  
nTPmatchedPerGEN = std.vector('int')()  
nTPunmatchedPerGEN = std.vector('int')()
etaGENmatched = std.vector('float')()  
nTPnoGEN = std.vector('int')()  
ptGENmatched = std.vector('float')()
dxyGENmatched = std.vector('float')()
deltaEta_MB1 = std.vector('float')()
deltaEta_MB2 = std.vector('float')()
deltaEta_MB3 = std.vector('float')()  
isMatchedEvents = std.vector('int')()  
etaUnmatchedEvents = std.vector('float')()
etaVals = np.round(np.arange(-1.2,1.2,0.1),1)

# Since the eta variable is not in the tree, we will write it as a numpy array
etaBranch = df.AsNumpy(["L1Phase2MuDTThDigi_eta"])["L1Phase2MuDTThDigi_eta"]

# Choose if we want to use eta from position or from slope
etaPos = 1 # 0 if we want to use eta from slope, 1 if we want to use eta from position

# start the loop
nTPmatchedPerGEN.clear()
nTPunmatchedPerGEN.clear()
etaGENmatched.clear()
ptGENmatched.clear()
dxyGENmatched.clear()
nTPmatched.clear()
nTPunmatched.clear()
nGenMuons.clear()
etaUnmatchedEvents.clear()
# Create a loop that matches each GEN muon with a trigger primitive based on the best eta correlation
for i in range(chain.GetEntries()):
  chain.GetEntry(i)

  # Get the vector with the entries for each event
  if etaPos == 0:
    eta_values = etaBranch[i]
  if etaPos == 1:
    eta_values = list(chain.L1Phase2MuDTThDigi_etaLUT)
  etaGEN_values = list(chain.GenPart_eta)
  st_values = list(chain.L1Phase2MuDTThDigi_stNum)
  nTP_values = int(chain.nL1Phase2MuDTThDigi)
  pt_values = list(chain.GenPart_pt)
  dxy_values = list(chain.GenPart_dXY)
  nTPmatchedPerGEN_values = list(chain.nTPmatchedPerGEN)
  deltaEta_MB1_values = list(chain.L1Phase2MuDTThDigi_deltaEtaMB1)
  deltaEta_MB2_values = list(chain.L1Phase2MuDTThDigi_deltaEtaMB2)
  deltaEta_MB3_values = list(chain.L1Phase2MuDTThDigi_deltaEtaMB3)
  isMatched_values = list(chain.L1Phase2MuDTThDigi_isMatched)

  # Count the number of GEN muons that should be seen in the barrel per event
  nGM = 0
  for m in range(len(etaGEN_values)):
    if abs(etaGEN_values[m]) <= 1.2:
      nGM += 1
  # we don't do if nGEN == 0: continue because we are interested in the events that have 0 GEN muons but TP.
  # we are however not interested in the events that have 0 GEN muons and 0 TP or 0 TP
  if len(etaGEN_values) != 0:
    nGenMuons.push_back(nGM)
    # in nGenMuons we save the events that are not empty in GEN muons. The events with 0 GEN muons are the ones that have
    # |eta| > 1.2
  if len(etaGEN_values) == 0 or nGM == 0:
    nTPnoGEN.push_back(int(nTP_values))
    # here we are counting the number of trigger primitives in the events that are empty in GEN muons or don't have any 
    # muon that goes through the barrel 

  if len(eta_values) == 0:  # we are not interested in the events that have 0 TP
    continue   

  # Make an array with the number of matched TP per GEN muon and with the values of eta and pt for GEN muons
  l = 0
  for m in range(len(etaGEN_values)):
    if abs(etaGEN_values[m]) <= 1.2:
      nTPmatchedPerGEN.push_back(nTPmatchedPerGEN_values[l])
      l += 1
      etaGENmatched.push_back(etaGEN_values[m])
      ptGENmatched.push_back(pt_values[m])
      dxyGENmatched.push_back(dxy_values[m])
  
  
  for m in range(len(deltaEta_MB1_values)):
    deltaEta_MB1.push_back(deltaEta_MB1_values[m])
  for m in range(len(deltaEta_MB2_values)):
    deltaEta_MB2.push_back(deltaEta_MB2_values[m])
  for m in range(len(deltaEta_MB3_values)):
    deltaEta_MB3.push_back(deltaEta_MB3_values[m])  

  nTPmatched.push_back(len(deltaEta_MB1_values) + len(deltaEta_MB2_values) + len(deltaEta_MB3_values))
  # print("nTP matched: ", len(deltaEta_MB1_values) + len(deltaEta_MB2_values) + len(deltaEta_MB3_values))
  nTPunmatched.push_back(int(nTP_values) - (len(deltaEta_MB1_values) + len(deltaEta_MB2_values) + len(deltaEta_MB3_values)))
  # print("nTP unmatched: ", int(nTP_values) - (len(deltaEta_MB1_values) + len(deltaEta_MB2_values) + len(deltaEta_MB3_values)))
  
  nTPVals = [0]*28
  for eta, matched in zip(eta_values, isMatched_values): 
    if not matched and not np.isnan(eta):
      eta_rounded = math.floor(eta * 10) / 10
      index = etaVals.tolist().index(eta_rounded)
      nTPVals[index] += 1
  for m in range(len(nTPVals)):
    if nTPVals[m] != 0:
      isMatchedEvents.push_back(nTPVals[m])
      etaUnmatchedEvents.push_back(etaVals[m]+0.05)

# print("longitud nGENmuon: ", len(nGenMuons),"; longitud nTPmatched: ", len(nTPmatched), "; longitud nTPunmatched: ", len(nTPunmatched)) 

# Create histogram with deltaEta for pairs of matched muons and unmatched muons
histo_deltaEta_matched_st1 = ROOT.TH1I("histo_deltaEta_matched_st1", "MB1", 70, -0.01, 0.15)
for val in deltaEta_MB1:
  histo_deltaEta_matched_st1.Fill(val)
histo_deltaEta_matched_st2 = ROOT.TH1I("histo_deltaEta_matched_st2", "MB2", 70, -0.01, 0.15)
for val in deltaEta_MB2:
  histo_deltaEta_matched_st2.Fill(val)
histo_deltaEta_matched_st3 = ROOT.TH1I("histo_deltaEta_matched_st3", "MB3", 70, -0.01, 0.15)
for val in deltaEta_MB3:
  histo_deltaEta_matched_st3.Fill(val)

c13=TCanvas("c13","c13",900,300)
c13.Divide(3,1)
c13.cd(1)
histo_deltaEta_matched_st1.SetXTitle("deltaEta(TP,GEN)")
histo_deltaEta_matched_st1.Draw("HIST")
c13.cd(2)
histo_deltaEta_matched_st2.SetXTitle("deltaEta(TP,GEN)")
histo_deltaEta_matched_st2.Draw("HIST")
c13.cd(3)
histo_deltaEta_matched_st3.SetXTitle("deltaEta(TP,GEN)")
histo_deltaEta_matched_st3.Draw("HIST")
# c13.SaveAs("histo_deltaEta.png")

# plot the number of GEN muons and the number of TP
histo_nGen = ROOT.TH1I("histo_gen", "", 12, 0, 12)
for val in nGenMuons:
  histo_nGen.Fill(val)
histo_nTP = ROOT.TH1I("histo_tp", "", 12, 0, 12)
for val in nTPmatched:
  histo_nTP.Fill(val)
histo_nTPunmatched = ROOT.TH1I("histo_tp_unmatched", "", 12, 0, 12)
for val in nTPunmatched:
  histo_nTPunmatched.Fill(val)

print("Número TP matcheadas en total: ", sum(nTPmatched), "; ", sum(nTPmatchedPerGEN))

c14=TCanvas("c14","c14",600,600)
histo_nGen.SetLineColor(ROOT.kRed)
histo_nGen.SetMaximum(histo_nTP.GetMaximum() * 1.3)
histo_nGen.Draw("HIST")
histo_nTP.SetLineColor(ROOT.kBlue)
histo_nTP.Draw("HIST SAME")
histo_nTPunmatched.SetLineColor(ROOT.kGreen)
histo_nTPunmatched.Draw("HIST SAME")
legend = ROOT.TLegend(0.58, 0.75, 0.9, 0.9)
legend.AddEntry(histo_nGen, "# GEN muons", "l")
legend.AddEntry(histo_nTP, "# matched TP", "l")
legend.AddEntry(histo_nTPunmatched, "# unmatched TP", "l")
legend.Draw()
# c14.SaveAs("histo_nGen_nTP.png")

histo2D_etaTPmatched = TH2F("histo2D_etaTPmatched", "", 6, -1.50, 4.5, 28, -1.4, 1.4)
for x, y in zip(nTPmatchedPerGEN, etaGENmatched):
    histo2D_etaTPmatched.Fill(x, y)
can2D_3=TCanvas("can2D_3","c3",800,600)
histo2D_etaTPmatched.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
histo2D_etaTPmatched.SetYTitle("eta (GEN muon)")
histo2D_etaTPmatched.SetXTitle("# matched TP/GEN muon")
can2D_3.SaveAs("histo2D_etaTPmatched.png")  

histo2D_dxyTPmatched = TH2F("histo2D_dxyTPmatched", "", 6, -1.50, 4.5, 30, -0.3, 0.3)
for x, y in zip(nTPmatchedPerGEN, dxyGENmatched):
    histo2D_dxyTPmatched.Fill(x, y)
can2D_4=TCanvas("can2D_4","c4",800,600)
histo2D_dxyTPmatched.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
histo2D_dxyTPmatched.SetYTitle("dxy (GEN muon)")
histo2D_dxyTPmatched.SetXTitle("# matched TP/GEN muon")
can2D_4.SaveAs("histo2D_dxyTPmatched.png")

histo2D_dxyEtaGEN = TH2F("histo2D_dxyEtaGEN", "", 28, -1.4, 1.4, 30, -0.3, 0.3)
for x, y in zip(etaGENmatched, dxyGENmatched):
    histo2D_dxyEtaGEN.Fill(x, y)
can2D_5=TCanvas("can2D_5","c5",800,600)
histo2D_dxyEtaGEN.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
histo2D_dxyEtaGEN.SetYTitle("dxy (GEN muon)")
histo2D_dxyEtaGEN.SetXTitle("eta (GEN muon)")
# can2D_5.SaveAs("histo2D_dxyEtaGEN.png")

histo_nTPnoGEN = ROOT.TH1I("histo_nTPnoGEN", "", 12, 0, 12)
for val in nTPnoGEN:
  histo_nTPnoGEN.Fill(val)
c15=TCanvas("c15","c15",600,600)
histo_nTPnoGEN.Draw("HIST")
histo_nTPnoGEN.SetXTitle("# TP in events with no GEN muon")
# c15.SaveAs("histo_nTPnoGEN.png")

histo_nTPperGEN = ROOT.TH1I("histo_nTPperGEN", "", 6, -1, 5)
for val in nTPmatchedPerGEN:
  histo_nTPperGEN.Fill(val)
c16=TCanvas("c15","c15",600,600)
histo_nTPperGEN.Draw("HIST")
histo_nTPperGEN.SetXTitle("# matched TP per GEN muon")
# c16.SaveAs("histo_nTPperGEN.png")

histo2D_ptTPmatched = TH2F("histo2D_ptTPmatched", "", 6, -1.50, 4.5, 22, -5, 105)
for x, y in zip(nTPmatchedPerGEN, ptGENmatched):
    histo2D_ptTPmatched.Fill(x, y)
can2D_4=TCanvas("can2D_4","c4",800,600)
histo2D_ptTPmatched.Draw("colz") # colz sirve para los gráficos en 2D (azul, amarillo)
histo2D_ptTPmatched.SetYTitle("pt (GEN muon)")
histo2D_ptTPmatched.SetXTitle("# matched TP/GEN muon")
# can2D_4.SaveAs("histo2D_ptTPmatched.png")   

# histo for nTP unmatched and eta values
histo2D_eta_unmatched = ROOT.TH2F("histo_eta_unmatched", "# Unmatched TP per event vs eta_pos", 26,-0.5, 25.5, 28, -1.4, 1.4)
for x, y in zip(isMatchedEvents, etaUnmatchedEvents):
    histo2D_eta_unmatched.Fill(x, y)

canv2D_5 = ROOT.TCanvas("canv2D_5", "canv2D_5", 800, 600)
histo2D_eta_unmatched.Draw("colz")
histo2D_eta_unmatched.SetXTitle("# unmatched TP per event")
histo2D_eta_unmatched.SetYTitle("eta_pos TP")
canv2D_5.SaveAs("histo2D_eta_unmatched.png")

df = df.Define("filtered_unmatchedTPs_etaLUT", "L1Phase2MuDTThDigi_etaLUT[!L1Phase2MuDTThDigi_isMatched]")
histo_unmatchedTPs_etaLUT = df.Histo1D(("histo_unmatchedTPs_etaLUT", "", 28, -1.4, 1.4), "filtered_unmatchedTPs_etaLUT")
c17 = ROOT.TCanvas("c17", "c17", 600, 600)
histo_unmatchedTPs_etaLUT.Draw("HIST")
histo_unmatchedTPs_etaLUT.SetXTitle("etaLUT (Unmatched TP)")
histo_unmatchedTPs_etaLUT.SetYTitle("# unmatched TP")
c17.SaveAs("histo_unmatchedTPs_etaLUT.png")