#!/usr/bin/env python
import math  
import ROOT
import pandas as pd 
from array import array
from ROOT import TH1F, TH2F, TCanvas, TFile, TTree, std
import sys

# Remove stat boxes 
ROOT.gStyle.SetOptStat(0)

# Load the root file
input_files = [f"/pnfs/ciemat.es/data/cms/store/user/evsanche/L1DTTriggerPhase2/CMSSW_15_1_0_pre2/DYToLL_M-50_TuneCP5_14TeV-pythia8/DY_M50_Spring24_PU200_V44_reL1wTT/250529_144617/0000/output_Phase2_L1T_{i}.root" for i in range(1, 16)]
output_files = [f"output PU200/output_Phase2_L1T_ext_{i}.root" for i in range(1, 16)]
for infile, outfile in zip(input_files, output_files):
    file = TFile(infile)
    tree = file.Get("Events")
    events = tree.GetEntries()
    df = ROOT.RDataFrame("Events", file)

    # What's in the tree?
    # df.Describe().Print()

    # Read the text file
    file_path = 'eta_LUT.txt'
    column_names = ['wheel', 'sector', 'station', 'superlayer', 'layer', 'wire', 'wire_x_local', 'wire_z_global', 'eta']
    data = pd.read_csv(file_path, delim_whitespace=True, names=column_names, header=None)

    # Verifica que la columna 'wheel' sea la primera
    # print(data.head()) # pd.read_cvs reads the file as a dataframe and 
                                                     # delim_whitespace=True means that it will use any 
                                                     # whitespace as a delimiter

    # Create a new ROOT file to save the new tree with the new branch: L1Phase2MuDTThDigi_etaLUT
    outputFile = TFile(outfile, "RECREATE")
    newTree = tree.CloneTree(0)  # Clone the original tree structure and copying the data

    # Define a function that returns an eta value given the wheel, sector, station, layer and z value
    def get_eta(wheel_df, sector_df, station_df, z_df):
        # Filter the rows of the dataframe that match the current event
        filtered_data = data[(data['wheel'] == wheel_df) & (data['sector'] == sector_df) & (data['station'] == station_df)].copy()
    
        # Find the closest z value in the filtered data (checking first if the filtered data is not empty)
        if not filtered_data.empty:
            filtered_data["z_diff"] = abs(filtered_data["wire_z_global"] - z_df)
            closest_row = filtered_data.loc[filtered_data["z_diff"].idxmin()] # it finds the index of the row that has th
                                                                          # and filtered_data.loc[] uses the index to
                                                                          # adequate row in the filtered dataframe
            return float(closest_row["eta"])
        else:
            return float("nan")  

    # Define the new variables to be included in the new TTree
    eta = std.vector('float')()  # Vector dinámico
    nTPmatchedPerGEN = std.vector('int')() 
    isMatched = std.vector('bool')()
    matchingTP = std.vector('int')()
    stations = [1, 2, 3]
    deltaEta = {st: std.vector('float')() for st in stations}  # Create a dynamic deltaEta vector for each station. This way we can do deltaEta[1] in order to create the vector with delta eta for station 1
    minVal = {st: std.vector('float')() for st in stations}  
    index = {st: std.vector('int')() for st in stations}
    indexTP = {st: std.vector('int')() for st in stations}  

    # Define the columns in the dataframe that will be used to create the new branches
    scalez = 1500./65536
    scalek = 2./65536
    df=df.Define("L1Phase2MuDTThDigi_zPhys","L1Phase2MuDTThDigi_z* %f" %scalez) # permite definir una nueva columna en RDataFrame.
    df=df.Define("L1Phase2MuDTThDigi_kPhys","L1Phase2MuDTThDigi_k* %f" %scalek)
    df=df.Define("L1Phase2MuDTThDigi_theta","atan(1./L1Phase2MuDTThDigi_kPhys)")
    df=df.Define("L1Phase2MuDTThDigi_eta","-pow(-1,(L1Phase2MuDTThDigi_z<0))*log( abs(tan(L1Phase2MuDTThDigi_theta/2) ))")

    # Define the branch as a numpy array
    etaBranch = df.AsNumpy(["L1Phase2MuDTThDigi_eta"])["L1Phase2MuDTThDigi_eta"]

    # Create the new branch in the new TTree
    newTree.Branch("L1Phase2MuDTThDigi_etaLUT", eta)
    newTree.Branch("L1Phase2MuDTThDigi_deltaEtaMB1", minVal[1])
    newTree.Branch("L1Phase2MuDTThDigi_deltaEtaMB2", minVal[2])
    newTree.Branch("L1Phase2MuDTThDigi_deltaEtaMB3", minVal[3])
    newTree.Branch("nTPmatchedPerGEN", nTPmatchedPerGEN)
    newTree.Branch("L1Phase2MuDTThDigi_isMatched", isMatched)

    # Include in the new file the new branches: eta from LUT, delta eta for matched TP with Gen Muons for stations 1, 2, 3; nTPmatchedPerGEN (only for muons that go through the barrel)
    for i in range(tree.GetEntries()):
        tree.GetEntry(i)

        # Get the vector with the entries for each event
        wheel_values = list(tree.L1Phase2MuDTThDigi_whNum)
        sector_values = list(tree.L1Phase2MuDTThDigi_scNum)
        station_values = list(tree.L1Phase2MuDTThDigi_stNum)
        z_values = list(tree.L1Phase2MuDTThDigi_z)
        etaGEN_values = list(tree.GenPart_eta)
        eta_values = etaBranch[i]

        eta.clear()
        for j in range(len(wheel_values)):
            eta_lut = get_eta(wheel_values[j],sector_values[j],station_values[j],z_values[j]*scalez)
            # print("Event: ", i, ", muon: ", j, ", eta: ", eta_lut)

            # Fill the new branch with the eta value
            eta.push_back(eta_lut)

        # print("Event: ", i, ", eta_pos: ", eta, ", eta_gen: ", etaGEN_values)

        # Clear vectors
        for st in stations:
            deltaEta[st].clear()
            minVal[st].clear()
            index[st].clear()
            indexTP[st].clear()
        nTPmatchedPerGEN.clear()
        isMatched.clear()
        matchingTP.clear()
    
        # Choose if you want to use the eta derived from position (LUT) or slope (ntuples)
        etaPos = 1
        # if there are no TP in the event, continue to next event
        if etaPos == 0:
            if eta_values:
                for j, eta_val in enumerate(eta_values):
                    st = station_values[j]
                    deltas = [abs(eta_val - eta_gen) for eta_gen in etaGEN_values]
                    if deltas:
                        min_delta = min(deltas)
                        min_index = deltas.index(min_delta)
                        deltaEta[st].push_back(min_delta)
                        index[st].push_back(min_index)
                        indexTP[st].push_back(j)
    
                for l, eta_gen in enumerate(etaGEN_values):
                    if abs(eta_gen) > 1.2: 
                        continue

                    nTPGEN = 0
                    for st in stations:
                        matches = [(m, deltaEta[st][m]) for m in range(len(index[st])) if index[st][m] == l]
                        valid_deltas = [d for _, d in matches if d < 0.04]
                        indexTPaux = [indexTP[st][m] for m in range(len(index[st])) if index[st][m] == l]
                        if valid_deltas:
                            best_delta = min(valid_deltas)
                            minVal[st].push_back(best_delta)
                            for m in range(len(indexTPaux)):
                                if m == valid_deltas.index(best_delta):
                                    matchingTP.push_back(indexTPaux[m])
                                else:
                                    matchingTP.push_back(-1)
                            nTPGEN += 1
                    nTPmatchedPerGEN.push_back(nTPGEN)
                for m in range(len(eta_values)):
                    if m in matchingTP:
                        isMatched.push_back(True)
                    else:
                        isMatched.push_back(False)
            # print("isMatched: ", isMatched)

            newTree.Fill() 

        if etaPos == 1:
            if eta:
                for j, eta_val in enumerate(eta):
                    st = station_values[j]
                    deltas = [abs(eta_val - eta_gen) for eta_gen in etaGEN_values]
                    if deltas:
                        min_delta = min(deltas)
                        min_index = deltas.index(min_delta)
                        deltaEta[st].push_back(min_delta)
                        index[st].push_back(min_index)
                        indexTP[st].push_back(j)
    
                for l, eta_gen in enumerate(etaGEN_values):
                    if abs(eta_gen) > 1.2: 
                        continue

                    nTPGEN = 0
                    for st in stations:
                        matches = [(m, deltaEta[st][m]) for m in range(len(index[st])) if index[st][m] == l]
                        valid_deltas = [d for _, d in matches if d < 0.04]
                        indexTPaux = [indexTP[st][m] for m in range(len(index[st])) if index[st][m] == l]
                        if valid_deltas:
                            best_delta = min(valid_deltas)
                            minVal[st].push_back(best_delta)
                            for m in range(len(indexTPaux)):
                                if m == valid_deltas.index(best_delta):
                                    matchingTP.push_back(indexTPaux[m])
                                else:
                                    matchingTP.push_back(-1)
                            nTPGEN += 1
                        # if len(matches) > 0:
                        #     nTPGEN += 1
                    nTPmatchedPerGEN.push_back(nTPGEN)
                for m in range(len(eta_values)):
                    if m in matchingTP:
                        isMatched.push_back(True)
                    else:
                        isMatched.push_back(False)
            # print("isMatched: ", isMatched)

            newTree.Fill() 

    # Include in the new TTree new branches

    # Save the new TTree in the new ROOT file
    outputFile.Write()
    outputFile.Close()  

