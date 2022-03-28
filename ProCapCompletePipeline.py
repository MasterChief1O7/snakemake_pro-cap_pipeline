import numpy as np
import pandas as pd
import AnalysisFunctions as af
import bbi
import os.path
from scipy.ndimage import gaussian_filter1d
import Pro_CapPeaksCall as pcp
import bioframe as bf
import argparse
import pyensembl as pe

## external file required: Pro_CapPeaksCall.py, AnalysisFunctions.py
##

parser = argparse.ArgumentParser(description='Find the bidirectional peaks/events from fwd and rev Pro-Cap bigwig file')
parser.add_argument("-d",'--design', type=str, help='path to the design file',required=True)
parser.add_argument("-g",'--gaussSD',type=int,help='standard deviation(SD) for gaussian smoothing of bigWig coverage',default=10)
parser.add_argument("-ht",'--height',type=float,help='minimum height of the raw peaks',default=0.0)
parser.add_argument("-v",'--verbose',type=bool,help='print something and some steps',default=False)
parser.add_argument("-m1",'--maxDist1',type=int,help='maximum distance between the fwd and rev strand heights while finding ALL POSSIBLE PAIRS',default=300)
parser.add_argument("-m2",'--maxDist2',type=int,help='maximum distance between the fwd and rev strand heights while finding the BEST PAIRS',default=300)
parser.add_argument("-ts",'--tss',type=str,help='file with positions of transcripts, [chrom, start, end]',default=None)
parser.add_argument("-o",'--outDir', type=str, help='output file directory, without /, without extension',required=True)
parser.add_argument("-s",'--save',type=bool,help='save intermediate files',default=True)
args = parser.parse_args()


"""
    Getting the files names from the design file and loading them
"""
designDF = pd.read_csv(args.design)
if not (['group','replicate','fwd','rev'] == list(designDF.columns)):
    print(f"columns names should be {['group', 'replicate', 'fwd', 'rev']}")
    exit(0)
files = {}
for i in designDF.to_dict(orient="records"):
    files.setdefault(i['group'],{})
    files[i['group']].setdefault(f"R{i['replicate']}",{})
    files[i['group']][f"R{i['replicate']}"]["fwd"] = bbi.open(i['fwd'])
    files[i['group']][f"R{i['replicate']}"]["rev"] = bbi.open(i['rev'])


"""
    finding the raw peaks in fwd and rev strand and keeping only the filtered 
    ones
"""
rawPeaks = {}
for i,j in files.items(): ## loop over group
    rawPeaks[i] = {}
    for k,l in j.items(): ## loop over replicate
        rawPeaks[i][k] = {}
        for m,n in l.items(): ## loop over strand
            if os.path.isfile(f"{args.outDir}/{i}.{k}.{m}.lowHeightFilteredPeaks"):
                rawPeaks[i][k][m] = pd.read_csv(f"{args.outDir}/{i}.{k}.{m}.lowHeightFilteredPeaks", 
                                                sep="\t"
                                               )
                print(f"loaded already present file: {args.outDir}/{i}.{k}.{m}.lowHeightFilteredPeaks")

            elif os.path.isfile(f"{args.outDir}/{i}.{k}.{m}.rawPeaks"):
                rawPeaks[i][k][m] = pd.read_csv(f"{args.outDir}/{i}.{k}.{m}.rawPeaks", 
                                                sep="\t"
                                               )
                print(f"loaded already present file: {args.outDir}/{i}.{k}.{m}.rawPeaks")

            else:
                print(f"calculating raw peaks for: {i}.{k}.{m}")
                rawPeaks[i][k][m] = pcp.PeaksForAllChrom(n, 
                                                         height=args.height, 
                                                         gaussianSD=args.gaussSD, 
                                                         verbose=args.verbose
                                                        ) # calculated raw peaks
                rawPeaks[i][k][m] = af.ChromosomestoDF(rawPeaks[i][k][m]) # convert dict to DF
                if args.save:
                    rawPeaks[i][k][m].to_csv(f"{args.outDir}/{i}.{k}.{m}.rawPeaks", 
                                             sep="\t", 
                                             index=None
                                            )
                    print(f"saved file: {args.outDir}/{i}.{k}.{m}.rawPeaks")

                print(f"filtering low height peaks from raw peaks for: {i}.{k}.{m}")
                rawPeaks[i][k][m] = pcp.RemoveLowHeightPeaks(rawPeaks[i][k][m]) # kept only filtered ones
                if args.save:
                    rawPeaks[i][k][m].to_csv(f"{args.outDir}/{i}.{k}.{m}.lowHeightFilteredPeaks", 
                                             sep="\t", 
                                             index=None
                                            )
                    print(f"saved file: {args.outDir}/{i}.{k}.{m}.lowHeightFilteredPeaks")


"""
    finding all the closest fwd-rev strand peaks pairs with in {maxDist} genomic distance
"""
allPairs = {}
for i,j in files.items(): ## loop over group
    allPairs[i] = {}
    for k,l in j.items(): ## loop over replicate
        if os.path.isfile(f"{args.outDir}/{i}.{k}.allPairs"):
            allPairs[i][k] = pd.read_csv(f"{args.outDir}/{i}.{k}.allPairs", 
                                                sep="\t"
                                               )
            print(f"loaded already present file: {args.outDir}/{i}.{k}.allPairs")
        else:
            print(f"finding all pairs for: {i}.{k}")
            allPairs[i][k] = pcp.ClosestPeakUsingBioframe(rawPeaks[i][k]["fwd"], 
                                                          rawPeaks[i][k]["rev"], 
                                                          maxDist=args.maxDist1
                                                         )
            
#             if args.save: ## avoide saving them as they are huge (>500mb) in size
#                 allPairs[i][k].to_csv(f"{args.outDir}/{i}.{k}.allPairs", 
#                                          sep="\t", 
#                                          index=None
#                                         )
#                 print(f"saved file: {args.outDir}/{i}.{k}.allPairs")


"""
    finding the best rev peak for each fwd peak and vice versa &
    finding the best pair from rev and fwd peaks &
    getting the sum of coverage for best pairs of fwd and rev strand peaks &
    adding columns for fwd and rev strand coverage
"""
bestPairs = {}
for i,j in files.items(): ## loop over group
    bestPairs[i] = {}
    for k,l in j.items(): ## loop over replicate
        if os.path.isfile(f"{args.outDir}/{i}.{k}.bestPairs"):
            bestPairs[i][k] = pd.read_csv(f"{args.outDir}/{i}.{k}.bestPairs", 
                                                sep="\t"
                                               )
            print(f"loaded already present file: {args.outDir}/{i}.{k}.bestPairs")
        else:
            print(f"finding best fwd-rev pairs for: {i}.{k}")
            allRealPairs = allPairs[i][k].query(f"dist >= 0 & dist <= {args.maxDist2}")
            
            allFwdBestRev = allRealPairs.loc[allRealPairs.groupby(by=["chr_1","pos_1"]).peak_heights_2.idxmax(),:]
            allRevBestFwd = allRealPairs.loc[allRealPairs.groupby(by=["chr_2","pos_2"]).peak_heights_1.idxmax(),:]
            
            bestPairs[i][k] = allFwdBestRev.merge(allRevBestFwd, how="inner")
            
            print(f"getting coverage for best fwd-rev pairs for: {i}.{k}")
            covBestPairsSum = pcp.FetchRegionCoverageAll(l["fwd"], 
                                                     l["rev"], 
                                                     bestPairs[i][k], 
                                                     dist=50+args.gaussSD, 
                                                     operation=np.sum, 
                                                     gaussianSD=args.gaussSD
                                                    )
            bestPairs[i][k] = bestPairs[i][k].assign(fwd=covBestPairsSum["fwd"], 
                                     rev=covBestPairsSum["rev"])
            if args.save:
                bestPairs[i][k].to_csv(f"{args.outDir}/{i}.{k}.bestPairs", 
                                         sep="\t", 
                                         index=None
                                        )
                print(f"saved file: {args.outDir}/{i}.{k}.bestPairs")

for i,j in bestPairs.items(): ## loop over group
    for k,l in j.items(): ## loop over replicate
        bestPairs[i][k] = l.rename({"chr_1":"chrom","pos_2":"start","pos_1":"end"}, 
                                   axis=1
                                  ).drop(["peak_heights_1","prominences_1","peak_heights_2","prominences_2","chr_2"], 
                                         axis=1
                                        )

"""
    Overlap with transcripts
"""
if args.tss is None:
    mm9ReleasePointer = pe.EnsemblRelease(67, species="mouse")
    transcripts = pcp.GetTranscriptsFromEnsembl(mm9ReleasePointer)
    promoterRegions = pcp.TSSFromTranscripts(transcripts).drop_duplicates()
else:
    promoterRegions = pcp.TSSFromTranscripts(args.tss).drop_duplicates()
    

pairsNearestPromoter = {}
for i,j in bestPairs.items(): ## loop over group
    pairsNearestPromoter[i] = {}
    for k,l in j.items(): ## loop over replicate
        pairsNearestPromoter[i][k] = bf.closest(l,promoterRegions)
        if args.save:
            pairsNearestPromoter[i][k].to_csv(f"{args.outDir}/{i}.{k}.pairsNearestPromoter", 
                                     sep="\t", 
                                     index=None
                                    )
            print(f"saved file: {args.outDir}/{i}.{k}.pairsNearestPromoter")
            
"""
    Overlap with atac-seq peaks
"""



"""
    aggregate analysis of replicates
"""
