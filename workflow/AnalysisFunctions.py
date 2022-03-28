import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import re
import bbi
import glob
import cooler
import cooltools
import copy
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d
from matplotlib.ticker import FormatStrFormatter
import plotly.graph_objects as go

def BigwigReaderByBin(fwd, 
                      rev, 
                      bins, 
                      metadata=True
                     ):
    """
        Return the number of reads in a dictionary, binning the reads into
        number of bins provided at the time of function call.
       
        PARAMETERS
        ----------
        fwd: str
            path of file with forward filtered reads
        rev: str 
            path of file with reverse filtered reads
        bins: int 
            number of bins, to bin the reads into
        metadata: bool, default True 
            to get the chromosome sizes and zooms(?) in the dictionary too
        
        OUTPUT
        ------
        chromDict : dictionary with dataframe of all the chromosomes
                    with positions, forward, and reverse columns where 
                    forward are reads from fwd and reverse are reads 
                    from rev.
    """
    chromDict = {}
    with bbi.open(fwd) as bw1, bbi.open(rev) as bw2:
        chromSizes = bw1.chromsizes
        for chrom in chromSizes.keys():
            if '_' not in chrom:
                st = 0 # chromosome start position
                ed = chromSizes[chrom] # chromosome end position
                pos = np.linspace(st, 
                                  ed, 
                                  bins
                                 ).astype('int') # position of bins
                fwdReads = bw1.fetch(chrom, 
                                     st, 
                                     ed, 
                                     bins=bins
                                    ) # smoothened forward filtered reads divided into bins
                revReads = bw2.fetch(chrom, 
                                     st, 
                                     ed, 
                                     bins=bins
                                    ) # smoothened reverse filtered reads divided into bins
                oneChromDict = {'position':pos,'forward':fwdReads,'reverse':revReads}
                chromDict[chrom] = pd.DataFrame(oneChromDict)
        if metadata:
            chromDict["chromsizes"] = {key:chromSizes[key] for key in chromSizes if '_' not in key}
            chromDict['zooms'] = {"fwd":bw1.zooms,"rev":bw2.zooms}
    return(chromDict)

def BigwigReaderByRes(fwd, 
                      rev, 
                      res, 
                      metadata=True
                     ):
    """
        Return the number of reads in a dictionary, binning the reads into
        number of bins provided at the time of function call.
        
        PARAMETERS
        ----------
        fwd: str 
            path of file with forward filtered reads
        rev: str
            path of file with reverse filtered reads
        res: int
            resolution according to which number of bins will be calculated, 
            to bin the reads into
        metadata: bool, default True 
            to get the chromosome sizes and zooms(?) in the dictionary too
        
        OUTPUT
        ------
        chromDict : dictionary with dataframe of all the chromosomes
                    with positions, forward, and reverse columns where 
                    forward are reads from fwd and reverse are reads 
                    from rev.
    """
    chromDict = {}
    with bbi.open(fwd) as bw1, bbi.open(rev) as bw2:
        chromSizes = bw1.chromsizes
        for chrom in chromSizes.keys():
            if '_' not in chrom:
                st = 0 # chromosome start position
                ed = chromSizes[chrom] # chromosome end position
                bins = ed//res
                pos = np.linspace(st, 
                                  ed, 
                                  bins
                                 ).astype('int') + res//2 # position of bins
                fwdReads = bw1.fetch(chrom, 
                                     st, 
                                     ed, 
                                     bins=bins
                                    ) # smoothened forward filtered reads divided into bins
                revReads = bw2.fetch(chrom, 
                                     st, 
                                     ed, 
                                     bins=bins
                                    ) # smoothened reverse filtered reads divided into bins
                oneChromDict = {'position':pos,'forward':fwdReads,'reverse':revReads}
                chromDict[chrom] = pd.DataFrame(oneChromDict)
        if metadata:
            chromDict["chromsizes"] = {key:chromSizes[key] for key in chromSizes if '_' not in key}
            chromDict['zooms'] = {"fwd":bw1.zooms,"rev":bw2.zooms}
    return(chromDict)

# def PlotRangeSlider(dataTupleList,labelList):
#     """
#     To plot the data with range slider from plotly
#     Note: Provide data and lables both as a list
    
#     PARAMETER
#     ---------
#     dataTupleList : list of tuple of x,y data
#                     eg: [(x1,y1), (x2,y2), (x3,y3), ...]
#     labelList     : list of labels for x,y data
#                     eg: ["label for (x1,y1)", "label for (x2,y2)", "label for (x3,y3)", ...]
    
#     OUTPUT
#     ------
#     fig : figure object from go.Figure() from plotly
#     """
#     traces = len(dataTupleList)
#     fig = go.Figure()
#     for i,(x,y) in enumerate(dataTupleList):
#         fig.add_trace(
#             go.Scatter(x=x, y=y,name=labelList[i],showlegend=True))
    
#     fig.update_layout(
#         xaxis=dict(
#             rangeslider=dict(visible=True)
#         ),
#         xaxis_title="Genomic coordinates",
#         yaxis_title="Normalized reads",
#         margin=dict(l=40, r=0, b=40, t=10)
#     )
#     return(fig)

# def EnhancerDetection(chrDict,res):
#     fwdList = gaussian_filter1d(chrDict["reverse"],2)
#     revList = gaussian_filter1d(chrDict["forward"],2)
#     enhancerSignal = []
#     fwdMean = np.mean(fwdList[fwdList > 0])
#     revMean = np.mean(revList[revList > 0])
#     avgBinSize = 10 ## Kb
#     for i in range(len(fwdList)):
#         if i < avgBinSize or i > len(fwdList) - avgBinSize:
#             enhancerSignal.append([chrDict['position'][i],0])
#         else :
#             fwdSegMean = np.mean(fwdList[i:i+10])
#             revSegMean = np.mean(revList[i-10:i])
#             wholeSegMean = np.mean((fwdList[i:i+10],revList[i-10:i]))
#             if (fwdSegMean>fwdMean and revSegMean>revMean) and abs(fwdSegMean-revSegMean)<wholeSegMean:
#                 enhancerSignal.append([chrDict['position'][i],1])
#             else :
#                 enhancerSignal.append([chrDict['position'][i],0])
#     return(np.array(enhancerSignal))

def ReadMustacheLoops(filePath, 
                      fdrFilter=None
                     ):
    """
        From a loop file generated by mustache loop caller return a dataframe
        with columns:
        chrom1 | start1 | end1 | chrom2 | start2 | end2 | pos1 | pos2 | distance
        
        PARAMETERS
        ----------
        filePath: str 
            path to mustache loops file (.tsv)
        fdrFilter: float/None, default None 
            to filter reads based on FDR (false detection rate), loops with 
            FDR < fdrFilter will be selected (optional)
        
        OUTPUT
        ------
        df : dataframe will columns given above
    """
    df = pd.read_csv(filePath, 
                     sep='\t'
                    )
    if fdrFilter != None:
        df.query(f"FDR <= {fdrFilter}", 
                 inplace=True
                ) 
        """
        NOTE: it will keep the old index so when calling like this: 
        df["start1"][0] it will not be able to find the index 0 if it is 
        removed therefore be carefule with this next time! Therefore 
        resetting the index in next line
        """
        df.reset_index(inplace=True, 
                       drop=True)
    df.drop(["FDR", "DETECTION_SCALE"], 
            axis=1, 
            inplace=True)
    df = df.rename(columns={"BIN1_CHR": "chrom1", 
                       "BIN1_START": "start1", 
                       "BIN1_END": "end1", 
                       "BIN2_CHROMOSOME": "chrom2", 
                       "BIN2_START": "start2", 
                       "BIN2_END": "end2"})
    resolution = df["end1"][0]-df["start1"][0]
    df["pos1"] = (df["start1"]+resolution/2).astype(int)
    df["pos2"] = (df["start2"]+resolution/2).astype(int)    
#     df["bin1"] = (df["start1"]/resolution).astype(int)
#     df["bin2"] = (df["start2"]/resolution).astype(int)
    df["distance"] = (df["pos2"] - df["pos1"]).astype(int)
    return(df)

def ReadChromosightLoops(filePath, 
                         pFilter=None
                        ):
    """
        From a loop file generated by chromosight loop caller return a dataframe
        with columns:
        chrom1 | start1 | end1 | chrom2 | start2 | end2 | pos1 | pos2 | distance

        PARAMETERS
        ----------
        filePath: str
            path to chromosight loops file (.tsv)
        pFilter: float/None, default None 
            to filter reads based on pvalue, loops with pvalue < pFilter will 
            be selected (optional)
        
        OUTPUT
        ------
        df : dataframe will columns given above

    """
    df = pd.read_csv(filePath, 
                     sep='\t'
                    )
    if pFilter != None:
        df = df.loc(df["pvalue"] <= pFilter)
    df.drop(["kernel_id", "iteration", "score", "pvalue", "qvalue", "bin1", "bin2"], 
            axis=1, 
            inplace=True
           )
    resolution = df["end1"][0]-df["start1"][0]
    df["pos1"] = (df["start1"]+resolution/2).astype(int)
    df["pos2"] = (df["start2"]+resolution/2).astype(int)    
    df["distance"] = ((df["pos2"] - df["pos1"]) * resolution).astype(int)
    return(df)

def FindCommonLoops(df1, df2, *dfs):
    """
        To find the common loops from 2 or more loop-dataframes generated from
        ReadChromosightLoops, or ReadMustacheLoops.
        Note: Resolution of all the dataframes must be same, otherwise it will 
              not detect any common loop.
        
        PARAMETERS
        ----------
        df1: pandas dataframe
        df2: pandas dataframe
        *dfs: more pandas dataframes (optional)
        
        OUTPUT
        ------
        commonLoops : dataframe with common loops
    """
    commonLoops = pd.merge(df1, 
                           df2, 
                           how="inner"
                          )
    if len(dfs) > 0:
        for df in dfs:
            commonLoops = pd.merge(commonLoops, 
                                   df, 
                                   how="inner"
                                  )
    return(commonLoops)

def CombineLoops(df1, 
                 df2, 
                 *dfs):
    """
        To combine loops from 2 or more dataframes into one and only unique 
        loops will be present in the returned dataframe.
        PARAMETERS
        ----------
        df1: pandas dataframe
        df2: pandas dataframe
        *dfs: more pandas dataframes (optional)
        
        OUTPUT
        ------
        combinedLoops : dataframe with combined loops
    """
    combinedLoops = pd.merge(df1, 
                             df2, 
                             how="outer", 
                             sort=True
                            )
    if len(dfs) > 0:
        for df in dfs:
            combinedLoops = pd.merge(combinedLoops, 
                                     df, 
                                     how="outer", 
                                     sort=True
                                    )
    return(combinedLoops)

def LoopBoundariesPlt(pos1, 
                      pos2
                     ):
    """
        To plot loop boundaries using pyplot from matplotlib
        Note: length of both the lists should be same and
              pos1 should be starting positions and pos2 should
              be end position and not vice versa
        
        PARAMETERS
        ----------
        pos1 : list
            list of loop starting positions
        pos2 : list 
            list of loop end position
        
        OUTPUT
        ------
        ax : axis from plt.sunplots()
    """
    fig,ax = plt.subplots(figsize=[10,4])
    for x1,x2 in zip(pos1, 
                     pos2
                    ):
        x = (x1+x2)/2
        y = np.pi * (x2 - x1)/8
        ax.plot([x1,x,x2], 
                [0,y,0], 
                color="blue"
               )
    plt.tight_layout()
    return(ax)

def LoopBoundariesGo(pos1, 
                     pos2
                    ):
    """
        To plot loop boundaries using graphs_objects from 
        plotly, also it will plot it with a range slider
        Note: length of both the lists should be same and
              pos1 should be starting positions and pos2 should
              be end position and not vice versa
        
        PARAMETERS
        ----------
        pos1 : list
            list of loop starting positions
        pos2 : list
            list of loop end position
        
        OUTPUT
        ------
        fig : figure object from go.Figure()
    """
    fig = go.Figure()
    for x1,x2 in zip(pos1, 
                     pos2
                    ):
        x = (x1+x2)/2
        y = np.pi * (x2 - x1)/8
        fig.add_trace(
            go.Scatter(x=[x1,x,x2], 
                       y=[0,y,0], 
                       mode="lines", 
                       showlegend=False,
                       line=dict(color='royalblue', 
                                 width=1
                                )
                      )
                    )
    
    fig.update_layout(
        xaxis=dict(
            rangeslider=dict(visible=True)
        ),
        xaxis_title="Genomic coordinates",
        yaxis_title="Normalized reads",
        margin=dict(l=40, 
                    r=10, 
                    b=40, 
                    t=10
                   )
    )
    return(fig)

def ReadMacs2Peaks(filePath, 
                   rowSkip=25
                  ):
    """
        Read the .xls file produced by MACS2 peaks finder and returns the peaks 
        data as a pandas dataframe with columns
        chr|start|end|length|abs_summit|pileup|-log10(pvalue)|fold_enrichment|-log10(qvalue)|name
        
        PARAMETERS
        ----------
        filePath: str
            path of the .xls file
        rowSkip: int
            number of rows to skip (default=25)
        
        OUTPUT
        ------
        peaks: pandas dataframe
    """
    peaks = pd.read_csv(filePath, 
                        skiprows=rowSkip, 
                        sep="\t"
                       )
    return(peaks)

# def CommonGROSeqPeaks(peaksDF1, 
#                       peaksDF2, 
#                       maxDist=1000
#                      ):
#     """
#         To find the common peaks between two peak-dataframes from macs2, the 
#         maximum distance between peaks will be decided by the maxDist 
#         parameter.
        
#         PARAMETERS
#         ----------
#         peaksDF1 : pandas dataframe of peaks
#         peaksDF2 : pandas dataframe of peaks
#         maxDist  : int, default 1000
#             maximum distance between the two peaks(optional)
        
#         OUTPUTS
#         -------
#         commonPeaks : pandas dataframe with columns:
#             ["start1","end1","length1","abs_summit1","start2","end2","length2","abs_summit2","diff"]
        
#     """
#     chromosomes = list(i for i in np.unique(peaksDF1["chr"]) if "_" not in i)
#     allChromPeaks1 = {}
#     allChromPeaks2 = {}
#     for chrom in chromosomes:
#         allChromPeaks1[chrom] = peaksDF1[peaksDF1["chr"] == chrom]
#         allChromPeaks2[chrom] = peaksDF2[peaksDF2["chr"] == chrom]

#     commonPeaks = {}
#     for chrom in chromosomes:
#         commonPeaks[chrom] = []
#         chromPeaks1 = np.array(allChromPeaks1[chrom][["start","end","length","abs_summit"]])
#         chromPeaks2 = np.array(allChromPeaks2[chrom][["start","end","length","abs_summit"]])
#         for i in chromPeaks1:
#             for j in chromPeaks2:
#                 dff = abs(i[-1]-j[-1])
#                 if dff < maxDist:
#                     commonPeaks[chrom].append(np.hstack([i,j,dff]))
#                     break
#                 elif j[-1]>i[-1]+maxDist:
#                     break
#         commonPeaks[chrom] = pd.DataFrame(commonPeaks[chrom],columns=["start1","end1","length1","abs_summit1","start2","end2","length2","abs_summit2","diff"])
#     return(commonPeaks)

# def PutativeEnhancerPeaks(peaksRev, 
#                           peaksFwd, 
#                           maxDist=1000
#                          ):
#     """
#         To find the common peaks between two peak-dataframes, the maximum 
#         distance between peaks will e decided by the maxDist parameter. 
#         This function is similar to 'CommanGROSeqPeaks' but it considers
#         the directionality of the peaks, 'peaksRev' is supposed to have peaks
#         from reverse strand and 'peaksFwd' is supposed to have peaks from 
#         forward strand. Based on their direction and difference this function 
#         will give putative enhancer positions.
        
#         PARAMETERS
#         ----------
#         peaksRev : pandas dataframe 
#             peaks from reverse strand
#         peaksFwd : pandas dataframe
#             peaks from forward strand
#         maxDist  : int, default 1000
#             maximum distance between the two peaks(optional)
        
#         OUTPUTS
#         -------
#         commonPeaks : pandas dataframe with columns:
#             ["start1","end1","length1","abs_summit1","start2","end2","length2","abs_summit2","diff"]
        
#     """
#     chromosomes = list(i for i in np.unique(peaksRev["chr"]) if "_" not in i)
#     allChromPeaksRev = {}
#     allChromPeaksFwd = {}
#     for chrom in chromosomes:
#         allChromPeaksRev[chrom] = peaksRev[peaksRev["chr"] == chrom]
#         allChromPeaksFwd[chrom] = peaksFwd[peaksFwd["chr"] == chrom]

#     commonPeaks = {}
#     for chrom in chromosomes:
#         commonPeaks[chrom] = []
#         chromPeaksRev = np.array(allChromPeaksRev[chrom][["start","end","length","abs_summit"]])
#         chromPeaksFwd = np.array(allChromPeaksFwd[chrom][["start","end","length","abs_summit"]])
#         for i in chromPeaksRev:
#             for j in chromPeaksFwd:
#                 dff = j[-1] - i[-1] #i.e. fwd is on the right and rev on the left
#                 if dff < maxDist and dff > 0:
#                     commonPeaks[chrom].append(np.hstack([i,j,dff]))
#                     break
#                 elif j[-1]>i[-1]+maxDist:
#                     break
#         commonPeaks[chrom] = pd.DataFrame(commonPeaks[chrom],columns=["start1","end1","length1","abs_summit1","start2","end2","length2","abs_summit2","diff"])
#     return(commonPeaks)

def PeakPositionPileup(df, 
                       ax=None
                      ):
    """
        To plot the pile-up of peak summit position with respect to its start 
        and end position.
        PARAMETERS
        ----------
        df : pandas dataframe
            Dataframe of the peaks
        ax : matplotlib axis object (optional)
            If given then histogram will be plotted on the given axis object
            
        OUTPUT
        ------
        ax : matplotlib axis object
            containing the histogram of normalized summit position
    """
    st = df["start"]
    ed = df["end"]
    summit = df["abs_summit"]
    
    ed -= st
    summit -= st
    st -= st
    
    summit/=ed
    ed/=ed
    if ax == None:
        fig,ax = plt.gca()
    ax.vlines(np.median(summit), 
              ymax=10000, 
              ymin=0, 
              ls="-.", 
              color='black'
             )
    ax.hist(summit, 
            bins=20, 
            alpha=0.6
           )
    return(ax)

def DFtoChromosomes(dataFrame, 
                    chromColumn, 
                    resetIndx=True, 
                    doSort=True
                   ):
    """
        convert any dataframe into dictionary of chromosomes' dataframe
        
        PARAMETERS
        ----------
        dataFrame: pandas dataframe
        chromColumn: str
            chromosome column name
        resetIndx: bool, default True
            if True, reset the index of each DF in each chromosome dataframe
        doSort: bool, default True
            if True, dataframe will be sorted (To be implemented later on)
        
        OUTPUT
        ------
        chromDict : dictionary of chromosomes with dataframe
    """
    
    chromosomes = list(i for i in np.unique(dataFrame[chromColumn]) if "_" not in i)
    chromDict = {}
    for chrom in chromosomes:
        chromDict[chrom] = dataFrame[dataFrame[chromColumn] == chrom]
        if resetIndx:
            chromDict[chrom].reset_index(inplace=True, 
                                         drop=True
                                        )
    return(chromDict)

def ChromosomestoDF(chromDict, 
                    includeChromCol=True
                   ):
    """
        convert any dataframe into dictionary of chromosomes' dataframe
        
        PARAMETERS
        ----------
        chromDict: dict
            dictionary of chromosomes with dataframe
        includeChromCol: bool, default True
            to include chromosome column ("chr") in dataframe or not
        
        OUTPUT
        ------
        df : pandas dataframe
    """
    chromDict = copy.deepcopy(chromDict)
    chromosomes = list(chromDict.keys())
    if includeChromCol:
        for chrom in chromosomes:
            chromDict[chrom].insert(loc=0, 
                                    column="chr", 
                                    value=[chrom for _ in range(len(chromDict[chrom]))]
                                   )
    df = pd.concat([chromDict[chrom] for chrom in chromosomes])
    df.reset_index(inplace=True, 
                   drop=True
                  )
    return(df)

def GetChromosomes(variable, 
                   chromColumn="chrom", 
                   includeUnknowns=False
                  ):
    """
        To get list of names of chromosomes from a dataframe or dict.
        
        Assuming that the dictionary and dataframe have keys as chromosomes, 
        and a column of chromosomes respectively. Also, assuming that all such 
        chromosomes has '_' in their name.
        
        PARAMETERS
        ----------
        variable: dict/pandas dataframe
        chromColumn: str, default chrom
            used only if variable is dataframe
        includeUnknowns: bool, default False
            to include unknown or random chromosomes, which are generally 
            present in generally sequencing files
        
        OUTPUT
        ------
        list of str, containing chromosomes names
    """
    if isinstance(variable,dict):
        if includeUnknowns:
            return(list(variable.keys()))
        elif ~includeUnknowns:
            return(list(i for i in list(variable.keys()) if "_" not in i))
    elif isinstance(variable,pd.core.frame.DataFrame):
        if includeUnknowns:
            return(list(i for i in np.unique(variable[chromColumn])))
        elif ~includeUnknowns:
            return(list(i for i in np.unique(variable[chromColumn]) if "_" not in i))
    else:
        print("variable should be either dict or dataframe!")
        return(0)
    
def CompareLoopsAcrossRes(res1DF, 
                          res2DF, 
                          commonOnly=False, 
                          returnOld=False
                         ):
    """
        To compare the loops positions at two different resolutions and find 
        the loops that are common in both resolutions. It will check if both 
        legs of the loop at lower resolution lie within the two legs at higher 
        resolution, if it is so then it will report those positions. 
        Finally, it can return all those positions that were common or a 
        dataframe with modified loops.
        Note: Idealy res1DF should have lower resolution than res2DF 
            (res1DF < res2DF)
        PARAMETERS
        ----------
        res1DF: pandas dataframe
            First dataframe of the loops (lower resolution)
        res2DF: pandas dataframe
            Second dataframe of the loops (higher resolution)
        commonOnly: bool, default False
            if True, only return the common loops with lower resolution
            if False, return all the loops with modified common loops
        returnOld: bool, default False
            if True, it will return the dictionay of chromosomes with old
            loops too.

        OUTPUT
        ------
        betterResDict: dictionary of dataframes
            chromosome dictionary with dataframes, if returnOld == True it 
            will return tuple with both chromosome dictionaries of old and 
            new loops
    """
    res1 = res1DF["end1"][0] - res1DF["start1"][0]
    res2 = res2DF["end1"][0] - res2DF["start1"][0]
    colNames = list(res1DF.columns)
#     if res1 == res2:
#         print("both resolutions are same, nothing to do then, exiting now!")
#         return(0)
    if res1 > res2:
        resTempDF = res1DF
        res1DF = res2DF
        res2DF = resTempDF
    
    res1ChromDict =  DFtoChromosomes(res1DF, 
                                     "chrom1"
                                    )
    res2ChromDict =  DFtoChromosomes(res2DF, 
                                     "chrom1"
                                    )
    
    chromosomes1 = list(res1ChromDict.keys())
    chromosomes2 = list(res2ChromDict.keys())
    
    chromosomes = sorted(list(set(chromosomes1) | set(chromosomes2)))
    """
    I was thinking of taking the intersection as explained below but changed 
    my mind because then final dictionary had some chromosomes missing 
    therefore I will check manually in the loop itself if the chromosome is
    present or not!
    
    Reason for considering intersection: 
    
    only taking the intersection of the chromosomes otherwise it causes 
    problems when chromosomes are not present in both of the dataframes.
    Because it is not able to find the chromosome in any one of the dfs.
    """
    
    oldResDict = {}
    betterResDict = {}
    for chrom in chromosomes:
        betterResDict[chrom] = []
        oldResDict[chrom] = []
        if chrom in chromosomes2:
            posRes2 = np.array(res2ChromDict[chrom][["start1","end1","start2","end2"]])
        else :
            posRes2 = []
        if chrom in chromosomes1:
            posRes1 = np.array(res1ChromDict[chrom][["start1","end1","start2","end2"]])
        else :
            posRes1 = []
        for pos2 in range(len(posRes2)): # outer loop is for higher resolution
            flag = True
            for pos1 in range(len(posRes1)): # inner loop is for lower resolution
                """
                for each higher resolution loop position we will try find a lower
                resolution loop and if we finds one then we will replace it with
                its better resolution (lower resolution)
                """
                if (posRes2[pos2][0] <= posRes1[pos1][0] and \
                    posRes2[pos2][1] >= posRes1[pos1][1]) and \
                    (posRes2[pos2][2] <= posRes1[pos1][2] and \
                     posRes2[pos2][3] >= posRes1[pos1][3]
                    ):
                    betterResDict[chrom].append(np.array(res1ChromDict[chrom].loc[pos1]))
                    oldResDict[chrom].append(np.array(res2ChromDict[chrom].loc[pos2]))
                    flag = False
#                     break
            if flag and not commonOnly:
                betterResDict[chrom].append(np.array(res2ChromDict[chrom].loc[pos2]))
                oldResDict[chrom].append(np.array(res2ChromDict[chrom].loc[pos2]))
        betterResDict[chrom] = pd.DataFrame(betterResDict[chrom], 
                                            columns=colNames
                                           )
        oldResDict[chrom] = pd.DataFrame(oldResDict[chrom], 
                                         columns=colNames
                                        )
    if returnOld:
        return(betterResDict, 
               oldResDict
              )
    else :
        return(betterResDict)
    
def SortFilesByRes(filesList):
    """
        Return list of tuples with file resolution and name in each tuple
        sorted with respect to the resoltion of files. Use consistent method 
        to name the files, i.e. it should either have all the resolutions in 
        kb (like 1kb, 10kb, 100kb and so on) or in basepairs (like 1000, 
        10000, 100000 and so on), or which ever you like. There should be only 
        one number in the file name or it won't be considered for the analysis 
        i.e. won't be there in the tuple.
        
        PARAMETERS
        ----------
        filesList: list of string
            list of all the file names
        
        OUTPUT
        ------
            sortedFileList : list of tuples
                list of tuples with file resolution and name in each tuple 
                sorted with respect to the resoltion
    """
    resDict = {}
    for file in filesList:
        fileRes = re.findall(r'\d+', 
                             file.split('/')[-1]
                            )
        if len(fileRes) != 1:
            print(f"cannot generate resolution form the filename: \"{file}\"")
            print(f"filename has either multiple numbers or no number at all")
            print(f"Therefore not considering the file: \"{file}\" for analysis")
            continue
        resDict[int(fileRes[0])] = file
    sortedRes = sorted(list(resDict.keys()))
    sortedFileList = []
    for i in sortedRes:
        sortedFileList.append((i, 
                               resDict[i]
                              )
                             )
    return(sortedFileList)

def CompareLoopsAcrossMultiRes(filesList, 
                               fdrFilter=0.05
                              ):
    """
        Return the final dataframe, after comparing across multiple resolutions 
        (in all the files), with common non-overlapping loops, consolidating 
        from all the files.
        PARAMETERS
        ----------
        filesList: list of strings
            List of file names to be loaded with loops in it (keep in mind 
            that the files names should be according to the sorting function 
            "SortFilesByRes")
        fdrFilter: float, default 0.05
            
        OUTPUT
        ------
        mergedLoops : dataframe
            pandas dataframe with all the loops merged into one after removing 
            the overlapping ones and selecting the loops at their best 
            resolution
    """
    sortedFiles = SortFilesByRes(filesList)[::-1] # reverse sorted actually
    
    loopsDFs = {}
    for file in sortedFiles:
        loopsDFs[file[1]] = ReadMustacheLoops(file[1], 
                                              fdrFilter=fdrFilter
                                             )
    resDict = {}
    for i in range(len(sortedFiles)-1): # ignoring last file because it is last file
        resDict[sortedFiles[i][0]] = ChromosomestoDF(CompareLoopsAcrossRes(loopsDFs[sortedFiles[i][1]], 
                                                                           loopsDFs[sortedFiles[i+1][1]]
                                                                          ), 
                                                     includeChromCol=False
                                                    )
        for j in range(i+2,len(sortedFiles)):
            resDict[sortedFiles[i][0]] = ChromosomestoDF(CompareLoopsAcrossRes(resDict[sortedFiles[i][0]], 
                                                                               loopsDFs[sortedFiles[j][1]]
                                                                              ), 
                                                         includeChromCol=False
                                                        )
    mergedLoops = loopsDFs[sortedFiles[-1][1]]
    """
    Here I have merge lowest resolution file separately because it is left 
    out from the loop, purposefully
    """ 
    for i in resDict.keys():
        mergedLoops = pd.merge(mergedLoops, 
                               resDict[i], 
                               how="outer"
                              ) ### here that strange thing is happening
#         print(i,mergedLoops["start1"].dtype)
#         print(mergedLoops)
        """
            strange behavior arrives here:

            when using WT sample it converts the int64 into float64 where as if i am 
            using KO sample it is not. And it happening specifically at the step 
            just above.
            
            Checked there are no nans also. dont know why it is happening
            
            seems like WT_100kb dataframe is causing it, but still dont know 
            why (-_-)
            
            Most probably a bug in pandas 
            "https://github.com/pandas-dev/pandas/issues/8596"
        """
    for i in list(mergedLoops.columns):
        if 'float' in str(mergedLoops[i].dtype):
            mergedLoops[i] = mergedLoops[i].astype(int)
    return(mergedLoops)

def FindOverlappingLoops(loopsDF1, 
                         loopsDF2, 
                         identicalDF=False
                        ):
    """
        To find loops that are overlapping within +-1 bin (later will add argument 
        that can let the use decide manually how many bins to consider to 
        decide overlap)
        
        PARAMETERS
        ----------
        loopsDF1: Dataframe of loops
            Dataframe of loops from one sample
        loopsDF2: Dataframe of loops
            Dataframe of loops from second sample
        identicalDF: bool, default False
            To tell, if the two files are same, otherwise it will return each 
            row twice
            
        OUTPUT
        ------
        commonLoopsDF1,commonLoopsDF2 : tuple of 2 dataframes
            first dataframe contains the loops from first file which had a 
            overlap in second file and second file contains the vice versa
    """
    colNames = list(loopsDF1.columns)
    loopsDict1 = DFtoChromosomes(loopsDF1, 
                                 "chrom1"
                                )
    loopsDict2 = DFtoChromosomes(loopsDF2, "chrom1"
                                )
    
    chromosomes1 = list(loopsDict1.keys())
    chromosomes2 = list(loopsDict2.keys())
    
    commonLoopsDict1 = {}
    commonLoopsDict2 = {}
    for i in chromosomes1:
        commonLoopsDict1[i] = []
        commonLoopsDict2[i] = []
        if i in chromosomes2:
            loops1Array = np.array(loopsDict1[i])
            loops2Array = np.array(loopsDict2[i])
            for loop1 in loops1Array:
                for loop2 in loops2Array:
                    res1 = loop1[2] - loop1[1]
                    res2 = loop2[2] - loop2[1]
                    """
                    pos1 is in 1.5 times the resolution in distance then they 
                    are overlapping, checking for both the loops since 
                    resolution of 2 loops can be different.
                    """
                    if ((loop1[6]-1.5*res1 <= loop2[6] <= loop1[6]+1.5*res1) and \
                        (loop1[7]-1.5*res1 <= loop2[7] <= loop1[7]+1.5*res1)) or \
                        ((loop2[6]-1.5*res2 <= loop1[6] <= loop2[6]+1.5*res2) and \
                         (loop2[7]-1.5*res2 <= loop1[7] <= loop2[7]+1.5*res2)):
                        commonLoopsDict1[i].append(loop1)
                        commonLoopsDict2[i].append(loop2)
                if identicalDF: #only for the case when the two DFs are identical
                    loops2Array = np.delete(loops2Array, 
                                            0, 
                                            axis=0
                                           )
            commonLoopsDict1[i] = pd.DataFrame(commonLoopsDict1[i], 
                                               columns=colNames
                                              )
            commonLoopsDict2[i] = pd.DataFrame(commonLoopsDict2[i], 
                                               columns=colNames
                                              )

    commonLoopsDF1 = ChromosomestoDF(commonLoopsDict1, 
                                     includeChromCol=False
                                    )
    commonLoopsDF2 = ChromosomestoDF(commonLoopsDict2, 
                                     includeChromCol=False
                                    )
    for i in colNames:
        if 'float' in str(commonLoopsDF1[i].dtype):
            commonLoopsDF1[i] = commonLoopsDF1[i].astype(int)
        if 'float' in str(commonLoopsDF2[i].dtype):
            commonLoopsDF2[i] = commonLoopsDF2[i].astype(int)
    return(commonLoopsDF1,commonLoopsDF2)         

def RemoveOverlappingLoops(loopsDF):
    """
        To remove loops that are overlapping (keeping the first occurance 
        only) within +-1 bin (later will add argument that can let the use 
        decide manually how many bins to consider to decide overlap)
        
        PARAMETERS
        ----------
        loopsDF: Dataframe of loops
            Dataframe of loops from one sample
            
        OUTPUT
        ------
        commonLoopsDF: dataframes
            dataframe contains the loops that have no overlapping loops 
            remaining
    """
    colNames = list(loopsDF.columns)
    loopsDict = DFtoChromosomes(loopsDF,"chrom1")
    chromosomes = list(loopsDict.keys())
    
    commonLoopsDict = {}
    for i in chromosomes:
        commonLoopsDict[i] = []
        loopsArray = np.array(loopsDict[i])
        for l1,loop1 in enumerate(loopsArray):
            for l2,loop2 in enumerate(loopsArray):
                res1 = loop1[2] - loop1[1]
                res2 = loop2[2] - loop2[1]
                """
                pos1 is in 1.5 times the resolution in distance then they 
                are overlapping, checking for both the loops since 
                resolution of 2 loops can be different.
                """
                if ((loop1[6]-1.5*res1 <= loop2[6] <= loop1[6]+1.5*res1) and \
                    (loop1[7]-1.5*res1 <= loop2[7] <= loop1[7]+1.5*res1)) or \
                    ((loop2[6]-1.5*res2 <= loop1[6] <= loop2[6]+1.5*res2) and \
                     (loop2[7]-1.5*res2 <= loop1[7] <= loop2[7]+1.5*res2)):
                    if res1 <= res2:
#                         print(l1,l2)
                        loopsArray[l2] = loopsArray[l1]
        commonLoopsDict[i] = pd.DataFrame(loopsArray, 
                                          columns=colNames
                                         )
        commonLoopsDict[i].drop_duplicates(inplace=True)
        
        
    commonLoopsDF = ChromosomestoDF(commonLoopsDict,
                                    includeChromCol=False
                                   )
    for i in colNames:
        if 'float' in str(commonLoopsDF[i].dtype):
            commonLoopsDF[i] = commonLoopsDF[i].astype(int)
    return(commonLoopsDF)

def RemoveOverlappingPeaksOneChrom(chromDF, 
                                   scoreThreshold=0.7, 
                                   maxDist=200
                                  ):
    """
        Remove dREG peaks that are overlapping.
        Peak with highest score will be chosen.
        
        PARAMATERS
        ----------
        chromDF: pandas dataframe
            single chromosome dataframe
        scoreThreshold: float, default 0.7
            dREG score threshold, peaks only above that will be considered
        maxDist: int, default 200
            maximum distace between peaks plus/minus maxDist
            
        OUTPUT
        ------
        filteredDF: pandas dataframe
            dataframe with overlapping peaks removed, having only non 
            overlapping peaks
    """
    sortedchromDF = chromDF.query(f"score >= {scoreThreshold}").sort_values(by="center")
    lst1 = []
    chromArray = np.array(sortedchromDF)
    for i in chromArray:
        st_idx = np.searchsorted(chromArray[:,-1], 
                                 i[-1]-maxDist*2
                                ) # this made it terribly fast imao!!
        ed_idx = np.searchsorted(chromArray[:,-1], 
                                 i[-1]+maxDist*2
                                )
        lst2 = []
        for j in chromArray[st_idx:ed_idx]:
            dif = j[-1] - i[-1]
            if dif > maxDist*2: # this condition is useless I know! will remove some other time!
                break
            elif abs(dif) < maxDist: # 200 seems to be a better value than 100 or 1000bp
                lst2.append(list(j))
        lst2 = np.array(lst2)
        lst1.append(lst2[np.argmax(lst2[:,3])]) # selecting peak based on highest score
    filteredDF = pd.DataFrame(lst1,columns=["chrom","start","end","score","probability","center"]).drop_duplicates()
    for i in sortedchromDF.keys():
        filteredDF[i] = filteredDF[i].astype(sortedchromDF[i].dtype)
    return(filteredDF)

def RemoveOverlappingPeaksAllChrom(chromDF, 
                                   scoreThreshold=0.7, 
                                   chromColumn="chrom", 
                                   maxDist=200
                                  ):
    """
        Remove dREG peaks that are overlapping for all chromosomes in a DF.
        Peak with highest score will be chosen.
        
        PARAMATERS
        ----------
        chromDF: pandas dataframe
            single or multiple chromosome dataframe
        scoreThreshold: float, default 0.7
            dREG score threshold, peaks only above that will be considered
        maxDist: int, default 200
            maximum distace between peaks plus/minus maxDist
            
        OUTPUT
        ------
        filteredDF: pandas dataframe
            dataframe with overlapping peaks removed, having only non 
            overlapping peaks for all the chromosomes in the chromDF
    """
    # calculate length of the df iterativelt to further filter out ###
    peaksDict = DFtoChromosomes(chromDF, 
                                chromColumn=chromColumn
                               )
    chromosomes = list(peaksDict.keys())
    filteredDict = {}
    for chrom in chromosomes:
        dfLen = len(peaksDict[chrom])
        filteredDict[chrom] = RemoveOverlappingPeaksOneChrom(peaksDict[chrom], 
                                                             scoreThreshold=scoreThreshold, 
                                                             maxDist=maxDist
                                                            )
        while True:
            if len(filteredDict[chrom]) == dfLen:
                break
            elif len(filteredDict[chrom]) < dfLen:
                dfLen = len(filteredDict[chrom])
            filteredDict[chrom] = RemoveOverlappingPeaksOneChrom(filteredDict[chrom], 
                                                                 scoreThreshold=scoreThreshold,  
                                                                 maxDist=maxDist
                                                                )
    return(ChromosomestoDF(filteredDict, 
                           includeChromCol=False
                          )
          )

def CommondREGPeaks(peaksDF1, 
                    peaksDF2, 
                    maxDist=1000, 
                    scoreThreshold=0.7, 
                    chromColumn="chrom", 
                    mergedOutput=True
                   ):
    """
        To find the common dREG peaks between two peaks-dataframes, the maximum 
        distance between peaks will be decided by the maxDist parameter.
        
        PARAMETERS
        ----------
        peaksDF1: pandas dataframe of peaks
        peaksDF2: pandas dataframe of peaks
        maxDist: int, default 200
            maximum distace between peaks plus/minus maxDist
        scoreThreshold: float, default 0.7
            dREG score threshold, peaks only above that will be considered
        chromColumn: str, default "chrom"
            chromosome column name
        mergedOutput: bool, default true
            merge dataframes for both of the input dataframes if True
        
        OUTPUTS
        -------
        commonPeaks: pandas dataframe(s)
        
    """
    allChromPeaks1 = DFtoChromosomes(peaksDF1, 
                                     chromColumn
                                    )
    allChromPeaks2 = DFtoChromosomes(peaksDF2, 
                                     chromColumn
                                    )
    chromosomes = list(allChromPeaks1.keys())
    
    commonPeaks = {}
    for chrom in chromosomes:
        commonPeaks[chrom] = []
        chromPeaks1 = np.array(allChromPeaks1[chrom].query(f"score > {scoreThreshold}"))
        chromPeaks2 = np.array(allChromPeaks2[chrom].query(f"score > {scoreThreshold}"))
        for i in chromPeaks1:
            st_idx = np.searchsorted(chromPeaks2[:,-1], 
                                     i[-1]-maxDist*2
                                    ) # this made it terribly fast imao!!
            ed_idx = np.searchsorted(chromPeaks2[:,-1], 
                                     i[-1]+maxDist*2
                                    )
            for j in chromPeaks2[st_idx:ed_idx]:
                dff = abs(i[-1]-j[-1])
                if dff <= maxDist:
                    commonPeaks[chrom].append(np.hstack([i,j,dff]))
        commonPeaks[chrom] = pd.DataFrame(commonPeaks[chrom], 
                                          columns=["chrom1","start1","end1","score1","probability1","center1","chrom2","start2","end2","score2","probability2","center2","abs_diff"])

    
    commonPeaksDF = ChromosomestoDF(commonPeaks, 
                                    includeChromCol=False
                                   )
    
    if mergedOutput:
        return(commonPeaksDF)
    
    elif ~mergedOutput:
        commonPeaksDF1 = commonPeaksDF[["chrom1","start1","end1","score1","probability1","center1"]]
        commonPeaksDF1.columns = ["chrom","start","end","score","probability","center"]

        commonPeaksDF2 = commonPeaksDF[["chrom2","start2","end2","score2","probability2","center2"]]
        commonPeaksDF2.columns = ["chrom","start","end","score","probability","center"]
        return((commonPeaksDF1, commonPeaksDF2))
        
def MergeAndFilterReplicates(*peaksDFs, 
                             scoreThreshold=0.7, 
                             maxDist=200
                            ):
    """
        Merge the replicates and remove overlapping peaks from final dataframe
        
        PARAMETERS
        ----------
        *peaksDFs: pandas dataframe(s)
        scoreThreshold: float, default 0.7
            dREG score threshold, peaks only above that will be considered
        maxDist: int, default 200
            maximum distace between peaks plus/minus maxDist        
        OUTPUT
        ------
        filteredDF: pandas dataframe
            merged dataframe with overlapping peaks removed      
    """
    mergedDF = pd.concat(peaksDFs)
    filteredDF = RemoveOverlappingPeaksAllChrom(mergedDF, 
                                                scoreThreshold=scoreThreshold, 
                                                maxDist=maxDist
                                               )
    return(filteredDF)

def FindUniqueRows(*dfs):
    """
        Find unique rows from given dataframes, i.e. removes the common rows
        
        PARAMETERS
        ----------
        dfs: pandas dataframes
        
        OUTPUT
        ------
        pandas dataframe
        
    """
    return(pd.concat(dfs).drop_duplicates(keep=False))

def FindOverlappingGenesOneChrom(chromDF, 
                                 chromGenesDF, 
                                 maxDist=1000, 
                                 mergedOutput=True
                                ):
    """
        FInd peaks that overalp with a gene position, for overlapping maxDist 
        will be used to determine the region of overlap.
        NOTE: many genes have same TSS so only first one will be considered
        
        PARAMETERS
        ----------
        chromDF: pandas dataframe
            single chromosome dataframe
        chromGenesDF: pandas dataframe
            single chromosome genes positions dataframe (with each column name 
            ending with _g)
        maxDist: int, default 200
            maximum distace between peaks plus/minus maxDist
        mergedOutput: bool, default true
            merge dataframes for both of the input dataframes if True
        OUTPUT
        ------
        pandas dataframe(s)
            dataframe with overlapping peaks and genes
    """
    
    mergedCols = list(chromDF.columns) + list(chromGenesDF.columns) + ["dist"]
    sortedChromArr = np.array(chromDF.sort_values(by="center"))
    sortedGenesArr = np.array(chromGenesDF.drop_duplicates("start_g").sort_values(by="start_g")) # currently hard coding it
    
    overlappingPos = []
    for peak in sortedChromArr:
        st_idx = np.searchsorted(sortedGenesArr[:,1], 
                                 peak[-1]-maxDist*2
                                )
        ed_idx = np.searchsorted(sortedGenesArr[:,1], 
                                 peak[-1]+maxDist*2
                                )
        for gene in sortedGenesArr[st_idx:ed_idx]:
            dif = peak[-1] - gene[1]
            if abs(dif) <= maxDist:
                overlappingPos.append(np.hstack([peak,gene,dif]))
    mergedDF = pd.DataFrame(overlappingPos, 
                            columns=mergedCols
                           ).drop_duplicates()
    if mergedOutput:
        return(mergedDF)
    elif ~mergedOutput:
        overlappingChromDF = mergedDF[list(chromDF.columns)]
        overlappingGenesDF = mergedDF[list(chromGenesDF.columns)]
        return(overlappingChromDF,overlappingGenesDF)
    
def FindOverlappingGenesAllChrom(chromDF, 
                                 chromGenesDF, 
                                 maxDist=1000, 
                                 chromColumn="chrom", 
                                 mergedOutput=True
                                ):
    """
        FInd peaks that overalp with a gene position, for overlapping maxDist 
        will be used to determine the region of overlap.
        
        PARAMATERS
        ----------
        chromDF: pandas dataframe
            single or multiple chromosome dataframe
        chromGenesDF: pandas dataframe
            single or multiple chromosome genes positions dataframe (with each 
            column name ending with _g)
        maxDist: int, default 200
            maximum distace between peaks plus/minus maxDist
        chromColumn: str, default "chrom"
            chromosome column name
        mergedOutput: bool, default true
            merge dataframes for both of the input dataframes if True
            
        OUTPUT
        ------
        pandas dataframe(s)
            dataframe with overlapping peaks and genes
    """
    peaksDict = DFtoChromosomes(chromDF, 
                                chromColumn=chromColumn
                               )
    genesDict = DFtoChromosomes(chromGenesDF, 
                                chromColumn=chromColumn+"_g"
                               )
    commonChromosomes = sorted(list(set(GetChromosomes(chromGenesDF, 
                                                       chromColumn=chromColumn+"_g"
                                                      )
                                       ) & set(GetChromosomes(chromDF, 
                                                              chromColumn=chromColumn
                                                             )
                                              )
                                   )
                              )
    overlapDict = {}
    for chrom in commonChromosomes:
        overlapDict[chrom] = FindOverlappingGenesOneChrom(peaksDict[chrom], 
                                                          genesDict[chrom], 
                                                          maxDist=maxDist, 
                                                          mergedOutput=True
                                                         )
    overlapDF = ChromosomestoDF(overlapDict, 
                                includeChromCol=False
                               )
    if mergedOutput:
        return(overlapDF)
    
    elif ~mergedOutput:
        overlappingPeaksDF = overlapDF[list(chromDF.columns)]
        overlappingGenesDF = overlapDF[list(chromGenesDF.columns)]
        return((overlappingPeaksDF,overlappingGenesDF))
    
def FindOverlappingGenesOneChromLoops(chromDF, 
                                      chromGenesDF, 
                                      blurLevel=1, 
                                      maxDist=1000, 
                                      mergedOutput=True
                                     ):
    """
        FInd peaks that overalp with a gene position, for overlapping maxDist 
        will be used to determine the region of overlap.
        NOTE: many genes have same TSS so only first one will be considered
        
        PARAMETERS
        ----------
        chromDF: pandas dataframe
            single chromosome dataframe
        chromGenesDF: pandas dataframe
            single chromosome genes positions dataframe (with each column name 
            ending with _g)
        blurLevel: int, default 1
            number of bins to consider the overlap other than the one in the 
            loop
        maxDist: int, default 1000
            maximum distace between peaks plus/minus maxDist
        mergedOutput: bool, default true
            merge dataframes for both of the input dataframes if True
        OUTPUT
        ------
        pandas dataframe(s)
            dataframe with overlapping peaks and genes
    """
    
    mergedCols = list(chromDF.columns) + list(chromGenesDF.columns) + ["dist"]
    sortedChromArrPos1 = np.array(chromDF.sort_values(by="pos1"))
    sortedChromArrPos2 = np.array(chromDF.sort_values(by="pos2"))
#     print(sortedChromArrPos1)
#     print(sortedChromArrPos2)
    sortedGenesArr = np.array(chromGenesDF.drop_duplicates("start_g").sort_values(by="start_g")) # currently hard coding it
    
    overlappingPos = []
    for loop in sortedChromArrPos1:
        st_idx = 0#np.searchsorted(sortedGenesArr[:,1],loop[-3]-maxDist*2)
        ed_idx = -1#np.searchsorted(sortedGenesArr[:,1],loop[-3]+maxDist*2)
        res = loop[2] - loop[1]
        blur = res*blurLevel
        for gene in sortedGenesArr[st_idx:ed_idx]:
            dif1 = abs(loop[-3] - gene[1])
            dif2 = abs(loop[-2] - gene[1])
            dif = dif1 if dif1 < dif2 else dif2
            if (loop[1]-blur <= gene[1] <= loop[2]+blur) or \
            (loop[4]-blur <= gene[1] <= loop[5]+blur):
                overlappingPos.append(np.hstack([loop,gene,dif]))
                
    mergedDF = pd.DataFrame(overlappingPos, 
                            columns=mergedCols
                           ).drop_duplicates()
    if mergedOutput:
        return(mergedDF)
    elif ~mergedOutput:
        overlappingChromDF = mergedDF[list(chromDF.columns)]
        overlappingGenesDF = mergedDF[list(chromGenesDF.columns)]
        return(overlappingChromDF, overlappingGenesDF)
    
def FindOverlappingGenesAllChromLoops(chromDF, 
                                      chromGenesDF, 
                                      blurLevel=1, 
                                      maxDist=1000, 
                                      chromColumn="chrom", 
                                      mergedOutput=True
                                     ):
    """
        Find peaks that overalp with a gene position, for overlapping maxDist 
        will be used to determine the region of overlap.
        
        PARAMATERS
        ----------
        chromDF: pandas dataframe
            single or multiple chromosome dataframe
        chromGenesDF: pandas dataframe
            single or multiple chromosome genes positions dataframe (with each 
            column name ending with _g)
        maxDist: int, default 200
            maximum distace between peaks plus/minus maxDist
        blurLevel: int, default 1
            number of bins to consider the overlap other than the one in the 
            loop
        chromColumn: str, default "chrom"
            chromosome column name
        mergedOutput: bool, default true
            merge dataframes for both of the input dataframes if True
            
        OUTPUT
        ------
        pandas dataframe(s)
            dataframe with overlapping peaks and genes
    """
    peaksDict = DFtoChromosomes(chromDF, 
                                chromColumn=chromColumn+"1"
                               )
    genesDict = DFtoChromosomes(chromGenesDF, 
                                chromColumn=chromColumn+"_g"
                               )
    commonChromosomes = sorted(list(set(GetChromosomes(chromGenesDF, 
                                                       chromColumn=chromColumn+"_g"
                                                      )
                                       ) & set(GetChromosomes(chromDF, 
                                                              chromColumn=chromColumn+"1"
                                                             )
                                              )
                                   )
                              )
    overlapDict = {}
    for chrom in commonChromosomes:
        overlapDict[chrom] = FindOverlappingGenesOneChromLoops(peaksDict[chrom], 
                                                               genesDict[chrom], 
                                                               blurLevel=blurLevel, 
                                                               maxDist=maxDist, 
                                                               mergedOutput=True
                                                              )
    
    overlapDF = ChromosomestoDF(overlapDict, 
                                includeChromCol=False
                               )
    
    if mergedOutput:
        return(overlapDF)
    
    elif ~mergedOutput:
        overlappingPeaksDF = overlapDF[list(chromDF.columns)]
        overlappingGenesDF = overlapDF[list(chromGenesDF.columns)]
        return((overlappingPeaksDF,overlappingGenesDF))
    
    
def FindOverlappingPeaksAndLoopsOneChrom(chromDF, 
                                         chromPeaksDF, 
                                         blurLevel=1, 
                                         maxDist=1000, 
                                         mergedOutput=True
                                        ):
    """
        Find peaks that overalp with a gene position, for overlapping maxDist 
        will be used to determine the region of overlap.
        NOTE: many genes have same TSS so only first one will be considered
        
        PARAMETERS
        ----------
        chromDF: pandas dataframe
            single chromosome dataframe
        chromPeaksDF: pandas dataframe
            single chromosome genes positions dataframe (with each column name 
            ending with _g)
        blurLevel: int, default 1
            number of bins to consider the overlap other than the one in the 
            loop
        maxDist: int, default 1000
            maximum distace between peaks plus/minus maxDist
        mergedOutput: bool, default true
            merge dataframes for both of the input dataframes if True
        OUTPUT
        ------
        pandas dataframe(s)
            dataframe with overlapping peaks and genes
    """
    
    mergedCols = list(chromDF.columns) + list(chromPeaksDF.columns) + ["dist"]
    sortedChromArrPos1 = np.array(chromDF.sort_values(by="pos1"))
    sortedChromArrPos2 = np.array(chromDF.sort_values(by="pos2"))
    sortedPeaksArr = np.array(chromPeaksDF.drop_duplicates("center").sort_values(by="center")) # currently hard coding it
    
    overlappingPos = []
    for loop in sortedChromArrPos1:
        res = loop[2] - loop[1]
        blur = res*blurLevel
        ## for loop's left anchor
        st_idx = np.searchsorted(sortedPeaksArr[:,-1],
                                 loop[1]-blur
                                )
        ed_idx = np.searchsorted(sortedPeaksArr[:,-1], 
                                 loop[2]+blur
                                )
        for peak in sortedPeaksArr[st_idx:ed_idx]:
            dif1 = abs(loop[-3] - peak[1])
            dif2 = abs(loop[-2] - peak[1])
            dif = dif1 if dif1 < dif2 else dif2
            if (loop[1]-blur <= peak[1] <= loop[2]+blur) or \
            (loop[4]-blur <= peak[1] <= loop[5]+blur):
                overlappingPos.append(np.hstack([loop,peak,dif]))
        
        ## for loop's right anchor
        st_idx = np.searchsorted(sortedPeaksArr[:,-1], 
                                 loop[4]-blur
                                )
        ed_idx = np.searchsorted(sortedPeaksArr[:,-1], loop[5]+blur
                                )
        for peak in sortedPeaksArr[st_idx:ed_idx]:
            dif1 = abs(loop[-3] - peak[1])
            dif2 = abs(loop[-2] - peak[1])
            dif = dif1 if dif1 < dif2 else dif2
            if (loop[1]-blur <= peak[1] <= loop[2]+blur) or \
            (loop[4]-blur <= peak[1] <= loop[5]+blur):
                overlappingPos.append(np.hstack([loop,peak,dif]))
                
    
    mergedDF = pd.DataFrame(overlappingPos, 
                            columns=mergedCols
                           ).drop_duplicates()
    if mergedOutput:
        return(mergedDF)
    elif ~mergedOutput:
        overlappingChromDF = mergedDF[list(chromDF.columns)]
        overlappingGenesDF = mergedDF[list(chromPeaksDF.columns)]
        return(overlappingChromDF,overlappingGenesDF)
    
def FindOverlappingPeaksAndLoopsAllChrom(chromDF, 
                                         chromPeaksDF, 
                                         blurLevel=1, 
                                         maxDist=1000, 
                                         chromColumn="chrom", 
                                         mergedOutput=True
                                        ):
    """
        Find peaks that overalp with a gene position, for overlapping maxDist 
        will be used to determine the region of overlap.
        
        PARAMATERS
        ----------
        chromDF: pandas dataframe
            single or multiple chromosome dataframe
        chromPeaksDF: pandas dataframe
            single or multiple chromosome genes positions dataframe (with each 
            column name ending with _g)
        maxDist: int, default 200
            maximum distace between peaks plus/minus maxDist
        blurLevel: int, default 1
            number of bins to consider the overlap other than the one in the 
            loop
        chromColumn: str, default "chrom"
            chromosome column name
        mergedOutput: bool, default true
            merge dataframes for both of the input dataframes if True
            
        OUTPUT
        ------
        pandas dataframe(s)
            dataframe with overlapping peaks and genes
    """
    peaksDict = DFtoChromosomes(chromDF, 
                                chromColumn=chromColumn+"1"
                               )
    genesDict = DFtoChromosomes(chromPeaksDF, 
                                chromColumn=chromColumn
                               )
    commonChromosomes = sorted(list(set(GetChromosomes(chromPeaksDF, 
                                                       chromColumn=chromColumn
                                                      )
                                       ) & set(GetChromosomes(chromDF, 
                                                              chromColumn=chromColumn+"1"
                                                             )
                                              )
                                   )
                              )
    overlapDict = {}
    for chrom in commonChromosomes:
        overlapDict[chrom] = FindOverlappingPeaksAndLoopsOneChrom(peaksDict[chrom], 
                                                                  genesDict[chrom], 
                                                                  blurLevel=blurLevel, 
                                                                  maxDist=maxDist, 
                                                                  mergedOutput=True
                                                                 )
    overlapDF = ChromosomestoDF(overlapDict, 
                                includeChromCol=False
                               )
    if mergedOutput:
        return(overlapDF)
    
    elif ~mergedOutput:
        overlappingPeaksDF = overlapDF[list(chromDF.columns)]
        overlappingGenesDF = overlapDF[list(chromPeaksDF.columns)]
        return((overlappingPeaksDF,overlappingGenesDF))