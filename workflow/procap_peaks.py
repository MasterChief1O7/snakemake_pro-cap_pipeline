"""Core functions for calling bidirectional Pro-cap peak pairs."""
import copy

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import bioframe as bf
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks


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


def PeaksFor1Chrom(bbiFilePointer, 
                   chromName, 
                   chromSize, 
                   chunkSize=100_000, 
                   height=0.0, 
                   prominence=0.0, 
                   gaussianSD=10
                  ):
    """
        Find peaks from given bbi file pointer for ONE chromosomes and return 
        their position, height, and prominence
        
        PARAMETER
        ---------
        bbiFilePointer: pointer to the bbi opened bigWig file
        chromName: str
            namr of the chromosome
        chromSize: int
            size of the chromosome
        chunkSize: int, default 100_000
            chunk size to get coverage from bigWig file, default value seemed 
            fastest when checked, but can be changed to something else too 
            withput changing the results
        height: float, default 0.0
            minimum height of the peaks
        prominence: float, default 0.0
            menimun prominence of the peaks
        gaussianSD: int, default 10
            standard deviation for gaussian filter
        
        OUTPUT
        ------
        dictionary 
            with position, height and prominence of peaks
            [pos, peak_heights, prominences]
    """
    chromBins = np.arange(0, 
                          chromSize, 
                          chunkSize
                         )
    chromBins[-1] = chromSize
    chromPeaksDict = {}
    chromPeaksDict["pos"] = []
    chromPeaksDict["peak_heights"] = []
    chromPeaksDict["prominences"] = []
    strandFlag = -1 if np.mean(bbiFilePointer.fetch(chromName, 1, -1)) < 0 else 1 # testing for positive or negative value

    for i in range(len(chromBins)-1):
        localRegion = gaussian_filter1d(bbiFilePointer.fetch(chromName, 
                                                             chromBins[i], 
                                                             chromBins[i+1]), 
                                                             gaussianSD
                                                            )
        localRegion *= strandFlag
        peaks,props = find_peaks(localRegion, 
                                 height=height, 
                                 prominence=prominence
                                )
        chromPeaksDict["pos"].extend(peaks + chromBins[i])
        chromPeaksDict["peak_heights"].extend(props["peak_heights"])
        chromPeaksDict["prominences"].extend(props["prominences"])
    chromPeaksDict = pd.DataFrame(chromPeaksDict)
    return(chromPeaksDict)


def PeaksForAllChrom(bbiFilePointer, 
                     chunkSize=100_000, 
                     height=0.0, 
                     prominence=0.0, 
                     gaussianSD=10
                    ):
    """
        Find peaks from giver bbi file pointer for ALL chromosomes and return 
        their position, height, and prominence
        
        PARAMETER
        ---------
        bbiFilePointer: pointer to the bbi opened bigWig file
        chunkSize: int, default 100_000
            chunk size to get coverage from bigWig file, default value seemed 
            fastest when checked, but can be changed to something else too 
            withput changing the results
        height: float, default 0.0
            minimum height of the peaks
        prominence: float, default 0.0
            menimun prominence of the peaks
        gaussianSD: int, default 10
            standard deviation for gaussian filter
        
        OUTPUT
        ------
        dictionary of dataframes
    """
    chroms = dict(bbiFilePointer.chromsizes)
    chroms = {i:chroms[i] for i in chroms.keys() if "chr" in i and 'M' not in i}
    chromPeaksDict = {}   # for peak position

    for chromName,chromSize in chroms.items():
        chromPeaksDict[chromName] = PeaksFor1Chrom(bbiFilePointer, 
                                                   chromName, 
                                                   chromSize, 
                                                   chunkSize=chunkSize, 
                                                   height=height, 
                                                   prominence=prominence, 
                                                   gaussianSD=gaussianSD
                                                  )
    return(ChromosomestoDF(chromPeaksDict))


def RemoveLowHeightPeaks(peaksDF, 
                         bins=100, 
                        ):
    """
        Return dataframe with low height peaks removed based on histogram 
        values. Rational for that is in cas eof pro-cap most of the heights 
        have same very low value which doesn't corresponds to any true peak, 
        therefore peaks with height below that can be ignored.
        
        The procedure is as follows:
            1. So first thing is get the histogram of peaks height
            2. then determine the max of the value of histogram
            3. determine the upper bin edge for that max histogram value
            4. discard the peaks that has height lower than that
        
        PARAMETERS
        ----------
        peaksDF: pandas dataframe
            data frame with peaks
        bins: int, default 100
            number of bins for histogram
        plotHistogram: bool, default False
            plot histogram calculated, along with the cut-off
            
        OUTPUT
        ------
        pandas dataframe
            filtered peaks dataframe, with low height peaks removed
    """
    peaksHistVals = np.histogram(np.log10(peaksDF["peak_heights"]),
                                 bins=bins
                                ) # using log10 scale for better resolution of heights
    histMaxHeight = peaksHistVals[0].max()
    histMaxHeightIndx = np.where(peaksHistVals[0]==histMaxHeight)[0]
    maxHeightBin = peaksHistVals[1][histMaxHeightIndx+1][-1] ## [-1] because sometimes there are two or more bins with highest value causing function to break (kinda bug fix!)
#     print(peaksHistVals[0][histMaxHeightIndx])
#     print(10**maxHeightBin)
    filteredPeaksDF = peaksDF.query(f"peak_heights > {10**maxHeightBin}") # because we used log10 previously
#     print(f"removing peaks with height below {10**maxHeightBin}")
    return(filteredPeaksDF)


def PlotHeightsHist(peaksDF, 
                    bins=100,
                    heightsCol="peak_heights",
                    ax=None, 
                    **kwargs
                   ):
    """
        Return dataframe with low height peaks removed based on histogram 
        values. Rational for that is in case of pro-cap most of the heights 
        have same very low value which doesn't corresponds to any true peak, 
        therefore peaks with height below that can be ignored.
        
        The procedure is as follows:
            1. So first thing is get the histogram of peaks height
            2. then determine the max of the value of histogram
            3. determine the upper bin edge for that max histogram value
            4. discard the peaks that has height lower than that
        
        PARAMETERS
        ----------
        peaksDF: pandas dataframe
            data frame with peaks
        bins: int, default 100
            number of bins for histogram
        heightsCol: str, default peaks_heights
            column name for peaks heights
        ax: axis object, default None
            plot histogram calculated, along with the cut-off
            
        OUTPUT
        ------
        matplotlib axis object
    """
    peaksHistVals = np.histogram(np.log10(peaksDF[heightsCol]),
                                 bins=bins
                                ) # using log10 scale for better resolution of heights
    allPeaks = len(peaksDF)
    histMaxHeight = peaksHistVals[0].max()
    histMaxHeightIndx = np.where(peaksHistVals[0]==histMaxHeight)[0]
    maxHeightBin = peaksHistVals[1][histMaxHeightIndx+1][-1] ## [-1] because sometimes there are two or more bins with highest value causing function to break (kinda bug fix!)
#     print(peaksHistVals[0][histMaxHeightIndx])
#     print(10**maxHeightBin)
    filteredPeaksDF = peaksDF.query(f"{heightsCol} > {10**maxHeightBin}") # because we used log10 previously
    acceptedPeaks = len(filteredPeaksDF)
    rejectedPeaks = allPeaks - acceptedPeaks
    if ax is None:
        ax = plt.gca()
    ax.hist(np.log10(peaksDF[heightsCol]), 
             bins=bins
            )
    ax.vlines(maxHeightBin, 
              ymin=0, 
              ymax=histMaxHeight, 
              color="black", 
              ls="--",
              label=f"height thres.: {10**maxHeightBin:.6f}"
              )
    ax.text(1.0, 0.0, 
            f"total: {allPeaks},\n accepted: {acceptedPeaks},\n rejected: {rejectedPeaks}",
            ha='right', va='bottom',
            transform=ax.transAxes
            )
    ax.set_xlabel("log10(peaks heights)")
    ax.set_ylabel("Frequency")
    ax.legend(loc="upper right")
#     print(f"removing peaks with height below {10**maxHeightBin}")
    return(ax)


def ClosestPeakUsingBioframe(peaksDF1, 
                             peaksDF2, 
                             maxDist=100
                            ):
    """
        For each peak in {peaksArray2} find the index of a closest peak in 
        {peaksArray1}, based on bioframe.overlap() function
        
        PARAMETER
        ---------
        peaksArray1: pandas dataframe
            pandas dataframe of peaks
        peaksArray2: pandas dataframe
            pandas dataframe of peaks
        maxDist: int, default 100
            maximum allowed distance between the two peaks 
        OUTPUT
        ------
        pandas dataframe
    """ 
    peaksDF1 = peaksDF1.assign(start=lambda df: df['pos'] - maxDist, 
                               end=lambda df: df['pos'] + maxDist)
    peaksDF2 = peaksDF2.assign(start=lambda df: df['pos'] - maxDist, 
                               end=lambda df: df['pos'] + maxDist)

    with bf.update_default_colnames(['chr','start','end']):
        pairs = bf.overlap(peaksDF1, 
                           peaksDF2, 
                           how='inner',
                           suffixes=("_1","_2")
                          )
        
    pairs = pairs.drop(['start_1', 'end_1', 'start_2', 'end_2'], 
                       axis='columns'
                      )
    pairs = pairs.assign(dist=lambda df: df["pos_1"] - df["pos_2"])
    
    return(pairs)


def PlotHist2dWith1DHists(
    x,
    y,
    bins=100,
    vmin=0,
    vmax=100,
    xlabel="",
    ylabel="",
    takelog10=True
):
    """
        Plot 2D histogram with 1D histograms for x and y axis
        
        PARAMETERS
        ----------
        x: 1D numpy array
        y: 1D numpy array
        bins: int, default 100
            number of bins for the hostogram
        vmin: float/int, default 0
            minimum value for the 2d histogram
        vmax: float/int, default 100
            maximum value for the 2d histogram
        xlabel: str, default ""
        ylabel: str, default ""
        takeLog10: bool, default True
            take log on x and y
        
        OUTPUT
        ------
        matplotlib axis object
    """
    left, width = 0.1, 0.65
    bottom, height = 0.1, 0.65
    spacing = 0.02


    rect_scatter = [left, bottom, width, height]
    rect_histx = [left, bottom + height + spacing, width, 0.2]
    rect_histy = [left + width + spacing, bottom, 0.2, height]

    fig = plt.figure(figsize=(8, 8))
    ax = fig.add_axes(rect_scatter)
    ax_histx = fig.add_axes(rect_histx, sharex=ax)
    ax_histy = fig.add_axes(rect_histy, sharey=ax)

    xMedian = np.nanmedian(x)
    yMedian = np.nanmedian(y)
    if takelog10:
        x = np.nan_to_num(np.log10(x),posinf=np.nan,neginf=np.nan)
        y = np.nan_to_num(np.log10(y),posinf=np.nan,neginf=np.nan)

    ax.hist2d(x,y,bins=bins,vmin=vmin,vmax=vmax)
    ax.axvline(np.median(x),ls='--',c='k')
    ax.axhline(np.median(y),ls='--',c='k')
    ax.set_aspect(1)
    ax.set(xlabel=xlabel,
           ylabel=ylabel,
          )

    ax_histx.hist(x,bins=bins)
    ax_histx.axvline(np.median(x),ls='--',c='k',label=f"median: {xMedian:.0f}")
    ax_histx.legend()
    
    ax_histy.hist(y,bins=bins, orientation='horizontal')
    ax_histy.axhline(np.median(y),ls='--',c='k',label=f"median: {yMedian:.0f}")
    ax_histy.legend()
    ax_histx.tick_params(axis="x", labelbottom=False)
    ax_histy.tick_params(axis="y", labelleft=False)
    
    return ax


def GetGenesFromEnsembl(ensemblReleasePointer):
    """
        To get coordinates of all the genes in the ensemble release that 
        pointer points to
        
        PARAMETERS
        ----------
        ensemblReleasePointer : pointer to ensemble release
            eg: pyensembl.EnsemblRelease(67,species="mouse")

        OUTPUT
        ------
        pandas dataframe
            genses dataframe
    """
    genes_ = ensemblReleasePointer.genes()
    genesInfo = {"gene_id":[],
                 "gene_name":[], 
                 "biotype":[],
                 "chrom":[],
                 "start":[], 
                 "end":[], 
                 "strand":[],
                 "genome":[]
                }
    for i in genes_:
        genesInfo["gene_id"].append(i.gene_id)
        genesInfo["gene_name"].append(i.gene_name)
        genesInfo["biotype"].append(i.biotype)
        genesInfo["chrom"].append(f"chr{i.contig}")
        genesInfo["start"].append(i.start)
        genesInfo["end"].append(i.end)
        genesInfo["strand"].append(i.strand)
        genesInfo["genome"].append(i.genome)
    genesDF = pd.DataFrame(genesInfo).drop_duplicates().sort_values(by=["chrom","start","end"]).reset_index(drop=True)
    return genesDF


def GetTSS(df, intervalLen=100):
    """
        Get TSS from a dataframe with strand column
        
        PARAMETERS
        ----------
        df: pandas dataframe
            dataframe with bedlike format
        intervalLen: int, default 100
            length of the intervals to return
        
        OUTPUT
        ------
        pandas dataframe
    """
    pos = []
    for i in np.array(df[["chrom","start","end","strand"]]):
        if i[3] == '-':
            pos.append(i[2])
        elif i[3] == '+':
            pos.append(i[1])
        else:
            pos.append(-1)
    pos = np.array(pos)
    tssDF = df.copy()
    tssDF["start"] = pos - intervalLen//2
    tssDF["end"] = pos + intervalLen//2
    return tssDF.drop_duplicates(subset=["chrom","start","end"]).sort_values(by=["chrom","start","end"]).reset_index(drop=True)


def GetGenebody(df, cutTssBy=1000):
    """
        Get genebody from a dataframe with strand column
        NOTE: genes with length shorter than cutTssBy will be ignored
        
        PARAMETERS
        ----------
        df: pandas dataframe
            dataframe with bedlike format
        cutTssBy: int, default 1000
            cut the genomic interval's TSS by this size
        
        OUTPUT
        ------
        pandas dataframe
    """
    genebodyDF = df.copy()
    genebodyDF["dist"] = genebodyDF["end"] - genebodyDF["start"]
    genebodyDF = genebodyDF.query(f"dist > {cutTssBy}",engine="python").reset_index(drop=True)
    for ic,i in enumerate(np.array(genebodyDF[["chrom","start","end","strand"]])):
        if i[3] == '-':
            genebodyDF.loc[ic,"end"] -= cutTssBy
        elif i[3] == '+':
            genebodyDF.loc[ic,"start"] += cutTssBy
    genebodyDF = genebodyDF.drop("dist",axis=1)
    return genebodyDF.drop_duplicates(subset=["chrom","start","end"]).sort_values(by=["chrom","start","end"]).reset_index(drop=True)
