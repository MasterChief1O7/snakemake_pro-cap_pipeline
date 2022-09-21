import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
import AnalysisFunctions as af
import bbi
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks, peak_prominences
import plotly.graph_objects as go
import bioframe as bf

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
    return(af.ChromosomestoDF(chromPeaksDict))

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

def ClosestPeak(peaksArray1, 
                peaksArray2, 
                isSorted=False, 
                maxDist=None
               ):
    """
        For each peak in {peaksArray2} find the index of a closest peak in 
        {peaksArray1}, based on np.searchsorted() function
        
        NOTE: if you want to find the bidirectional events from fwd and rev 
        strand peak positions, then {peaksArray1} should be rev strand and 
        {peaksArray2} should be fwd strand position otherwise the order of fwd 
        and rev peaks will be opposite i.e. fwd peaks will be matched on the 
        left side of the rev peak, which should be opposite for proper 
        bidirectional events.

        PARAMETER
        ---------
        peaksArray1 : numpy array / pandas dataframe
            1D array of positions / pandas dataframe of peaks
        peaksArray2 : numpy array / pandas dataframe
            1D array of positions / pandas dataframe of peaks
        isSorted : bool, default False
            if arrays are sorted or not, if False, they will be sorted with 
            np.sort(), if peaksArrays are dataframes then thety will be sorted 
            by first column using np.argsort
        maxDist : int or None, default None
            if None, return a pandas dataframe with all the peaks from the 
            {peaksArray1} which are closest to the peaks in {peaksArray2}, 
            
            if it is an *int* > 0, then return a pandas dataframe with peaks 
            from first array, second array and their distance in bp, filtered 
            w.r.t the {maxDist}, i.e. distance <= {maxDist}
        
        OUTPUT
        ------
        pandas dataframe
    """
    if (isinstance(peaksArray1,np.ndarray) or \
        isinstance(peaksArray1,pd.core.series.Series)) and \
        (isinstance(peaksArray2,np.ndarray) or \
         isinstance(peaksArray2,pd.core.series.Series)): 
        
        if ~isSorted:
            peaksArray1 = np.sort(peaksArray1)
            peaksArray2 = np.sort(peaksArray2)
        samePeaksPos = np.searchsorted(peaksArray1, 
                                       peaksArray2
                                      )
   
        peaksDist = peaksArray2 - peaksArray1[samePeaksPos - 1]
        combinedPos = np.column_stack([peaksArray1[samePeaksPos - 1], 
                                       peaksArray2, 
                                       peaksDist
                                      ]
                                     )
        combinedPos = pd.DataFrame(combinedPos, 
                                   columns=["pos1","pos2","dist"]
                                  )
        
        if isinstance(maxDist,int) and maxDist > 0:
            return(combinedPos.query(f"dist <= {maxDist} & dist >= {-maxDist}"))
        else:
            return(combinedPos)
        
    if isinstance(peaksArray1,pd.core.frame.DataFrame) and \
        isinstance(peaksArray2,pd.core.frame.DataFrame):
        if ~isSorted:
            peaksArray1 = np.array(peaksArray1)
            peaksArray2 = np.array(peaksArray2)
            peaksArray1 = peaksArray1[peaksArray1[:, 0].argsort()]
            peaksArray2 = peaksArray2[peaksArray2[:, 0].argsort()]
        samePeaksPos = np.searchsorted(peaksArray1[:,0], 
                                       peaksArray2[:,0]
                                      )
        
        peaksDist = peaksArray2[:,0] - peaksArray1[:,0][samePeaksPos - 1]
        combinedPos = np.column_stack([peaksArray1[samePeaksPos - 1], 
                                       peaksArray2, 
                                       peaksDist
                                      ]
                                     )
        combinedPos = pd.DataFrame(combinedPos,columns=['pos1', 
                                                        'peak_heights1', 
                                                        'prominences1', 
                                                        'pos2', 
                                                        'peak_heights2', 
                                                        'prominences2', 
                                                        'dist']
                                  )
        combinedPos["pos1"] = combinedPos["pos1"].astype(int)
        combinedPos["pos2"] = combinedPos["pos2"].astype(int)
        combinedPos["dist"] = combinedPos["dist"].astype(int)
        if isinstance(maxDist,int) and maxDist > 0:
            return(combinedPos.query(f"dist <= {maxDist} & dist >= {-maxDist}"))
        else:
            return(combinedPos)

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

def GetHeights(positions, 
               df, 
               colName="pos", 
               getProminences=False, 
               getDF=False
              ):
    """
        get heights/prominences of the peaks from their respective dataframe
        
        PARAMETERS
        ----------
        positions: list/1D numpy array
            list of positions
        df: pandas dataframe
            dataframe with peaks
        colName: str, default pos
            name of column with positions
        getProminences: bool, default: False
            return prominences along with heights
        getDF: bool, default: False
            return whole dataframe of selected peaks
        
        OUTPUT
        ------
        numpy array/ pandas dataframe
    """
    selectedDF = df[df[colName].isin(positions)]
    if getDF:
        return(selectedDF)
    elif getProminences:
        return(selectedDF[["peak_heights","prominences"]])
    else:
        return(np.array(selectedDF["peak_heights"]))
    
def FindFilterComparePeaks(bbiFilePointer1, 
                           bbiFilePointer2, 
                           chunkSize=100_000, 
                           height=0, 
                           prominence=0.0, 
                           maxDist=100, 
                           gaussianSD=10,
                           doFilter=True
                          ):
    """
        Find peaks from giver bbi file pointer for all chromosomes and return 
        their position, height, and prominence
        
        PARAMETER
        ---------
        bbiFilePointer1: pointer to the first bbi opened bigWig file
        bbiFilePointer2: pointer to the second bbi opened bigWig file
        chunkSize: int, default 100_000
            chunk size to get coverage from bigWig file, default value seemed 
            fastest when checked, but can be changed to something else too 
            withput changing the results
        height: float, default 0.0
            minimum height of the peaks
        prominence: float, default 0.0
            menimun prominence of the peaks 
        maxDist: int, default 100
            maximum allowed distance between the two peaks 
        gaussianSD: int, default 10
            standard deviation for gaussian filter
        doFilter: bool, default True
            filter the low height peaks
            NOTE: use filtering only when height and prominence are set to 0 
            otherwise filtering can remove informative peaks

        OUTPUT
        ------
        dictionary of dataframes
    """
    chroms = dict(bbiFilePointer1.chromsizes)
    chroms = {i:chroms[i] for i in chroms.keys() if "chr" in i and 'M' not in i}
    chromPeaksDict1 = {}
    chromPeaksDict2 = {}
    closestPeaks = {}
    for chromName,chromSize in chroms.items():
        chromPeaksDict1[chromName] = PeaksFor1Chrom(bbiFilePointer1, 
                                                    chromName, 
                                                    chromSize, 
                                                    chunkSize=chunkSize, 
                                                    height=height, 
                                                    prominence=prominence,
                                                    gaussianSD=gaussianSD
                                                   )
        chromPeaksDict2[chromName] = PeaksFor1Chrom(bbiFilePointer2, 
                                                    chromName, 
                                                    chromSize, 
                                                    chunkSize=chunkSize, 
                                                    height=height, 
                                                    prominence=prominence,
                                                    gaussianSD=gaussianSD
                                                   )
        totalPeaks1 = len(chromPeaksDict1[chromName]['pos'])
        totalPeaks2 = len(chromPeaksDict2[chromName]['pos'])
        
        if doFilter:
            chromPeaksDict1[chromName] = RemoveLowHeightPeaks(chromPeaksDict1[chromName])
            chromPeaksDict2[chromName] = RemoveLowHeightPeaks(chromPeaksDict2[chromName])
        filteredPeaks1 = len(chromPeaksDict1[chromName]['pos'])
        filteredPeaks2 = len(chromPeaksDict2[chromName]['pos'])
        
        closestPeaks[chromName] = ClosestPeak(chromPeaksDict2[chromName]["pos"], 
                                              chromPeaksDict1[chromName]["pos"], 
                                              maxDist=maxDist
                                             ) # order here matters to detect proper bidirectional event (see ClosestPeak() document)
        closestPeaksNum = len(closestPeaks[chromName])
        
        print(f"""Finished with {chromName}, for file 1,2, total peaks detected: 
        {totalPeaks1}, {totalPeaks2}, filtered peaks left: {filteredPeaks1}, 
        {filteredPeaks2}, closest peaks (maxDist={maxDist}): {closestPeaksNum}""")
    return(closestPeaks)

def PlotRangeSlider(dataTupleList, 
                    labelList
                   ):
    """
        plot range slider for any data using plotly
        Provide data and lables both as a list
        
        PARAMETERS
        ----------
        dataTupleList: [(x1,y1), (x2,y2), (x3,y3), ...]
        labelList: ["label for (x1,y1)", "label for (x2,y2)", "label for 
            (x3,y3)", ...]
        
        OUTPUT
        ------
        plotly.graph_objects.Figure object
    """
    traces = len(dataTupleList)
    fig = go.Figure()
    for i,(x,y) in enumerate(dataTupleList):
        fig.add_trace(go.Scatter(x=x, 
                                 y=y, 
                                 name=labelList[i], 
                                 showlegend=True
                                )
                     )
    
    fig.update_layout(xaxis=dict(rangeslider=dict(visible=True)), 
                      xaxis_title="Genomic coordinates", 
                      yaxis_title="Normalized reads", 
                      margin=dict(l=40, 
                                  r=0, 
                                  b=40, 
                                  t=10
                                 )
                     )
    return(fig)

def GetPeaksInRange(peaksArray, 
                    start, 
                    end
                   ):
    """
        Not to find peaks, but to get the peaks position within a range from a 
        dataframe of peaks
        
        PARAMETERS
        ----------
        peaksArray: 1D numpy array
            array of peaks
        start: int
            start position
        end: int
            end position
        
        OUTPUT
        ------
        numpy array
    """
    selectedPeaksArray = peaksArray[(start <= peaksArray) & (peaksArray <= end)]
    if len(selectedPeaksArray) == 0:
        print(f"No peaks in this range ({start} : {end})")
        return(0)
    return(selectedPeaksArray)

def PlotTrackWithPeaks(bbiFilePointer, 
                       bbiFilePointer2, 
                       chrom, 
                       start, 
                       end, 
                       peaksArray, 
                       peaksArray2,
                       gaussianSD=10
                      ):
    """
        Plot fwd and rev track with peaks positions labeled
        
        PARAMETERS
        ----------
        bbiFilePointer: pointer to the first bbi opened bigWig file
        bbiFilePointer2: pointer to the second bbi opened bigWig file
        chrom: str
            name of chromosome
        start: int
            starting position of chromosome
        end: int
            end position of chromosome
        peaksArray: numpy array
            array with peaks for first bigWig file
        peaksArray2: numpy array
            array with peaks for second bigWig file
        gaussianSD: int, default 10
            standard deviation for gaussian filtering
        OUTPUT
        ------
    """
    track = gaussian_filter1d(bbiFilePointer.fetch(chrom, 
                                                   start, 
                                                   end
                                                  ), 
                              gaussianSD
                             )
    peaks = GetPeaksInRange(peaksArray,start,end)
#     if (bbiFilePointer2 != None) and (peaksArray2 != None):
    track2 = gaussian_filter1d(bbiFilePointer2.fetch(chrom, 
                                                     start, 
                                                     end
                                                    ), 
                               gaussianSD
                              )
    peaks2 = GetPeaksInRange(peaksArray2, start, end)
        
    plt.figure(figsize=[20,5])
    plt.plot(np.arange(start, 
                       end
                      ), 
             track, 
             color="blue")
    plt.plot(np.arange(start, 
                       end
                      ), 
             track2, 
             color="red"
            )

    plt.scatter(peaks, 
                track[(peaks - start).astype(int)], 
                marker="*", 
                color="royalblue"
               )
    plt.scatter(peaks2, 
                track2[(peaks2 - start).astype(int)], 
                marker="*", 
                color="orange"
               )
    return(0)

def FetchRegionCoverage(bbiFilePointer, 
                        chrom, 
                        pos, 
                        dist=50, 
                        gaussianSD=10):
    """
        fetch the coverage from {bbiPointerFile} for a given chromosome 
        {chrom} at position {pos} +- dist, and filter the data with a gaussian 
        filter.
        
        PARAMETERS
        ----------
        bbiFilePointer: pointer to an bbi opened bigWig file
        chrom: str
            chromosome name
        pos: int
            position on the chromosome
        dist: int, default: 50
            +- distance to be considered from {pos} to fetch the coverage
        gaussianSD: int, default: 10
            standard deviation for gaussian filtering
            
        OUTPUT
        ------
        region: 1d numpy array
    """
    region = gaussian_filter1d(bbiFilePointer.fetch(chrom, 
                                                    pos-dist, 
                                                    pos+dist
                                                   ), 
                               gaussianSD
                              )
    return(region)

def FetchIntervalCoverage(bbiFilePointer, 
                          chrom, 
                          start, 
                          end, 
                          gaussianSD=10
                         ):
    """
        fetch the coverage from {bbiPointerFile} for a given chromosome 
        {chrom} inside interval from {start} to {end}, and filter the data with a gaussian 
        filter.
        
        PARAMETERS
        ----------
        bbiFilePointer: pointer to an bbi opened bigWig file
        chrom: str
            chromosome name
        start: int
            start position of the interval
        end: int
            end position of the interval
        gaussianSD: int, default: 10
            standard deviation for gaussian filtering
            
        OUTPUT
        ------
        region: 1d numpy array
    """
    region = gaussian_filter1d(bbiFilePointer.fetch(chrom,start,end),gaussianSD)
    return(region)

def FetchRegionCoverageAll(bbiFilePointerFwd, 
                           bbiFilePointerRev, 
                           peaksPairDF, 
                           dist=50, 
                           gaussianSD=10, 
                           operation=np.sum,
                           cols1=["chr_1","pos_1"],
                           cols2=["chr_2","pos_2"],
                           distCol="dist"
                          ):
    """
        fetch the coverage from {bbiPointerFileFwd} and {bbiPointerFileRev} 
        for all the positions in the peaksPairDF at positions +- dist, and 
        filter the data with a gaussian filter.
        
        PARAMETERS
        ----------
        bbiFilePointerFwd: pointer to an bbi opened bigWig file
        bbiFilePointerRev: pointer to an bbi opened bigWig file
        peaksPairDF: pandas dataframe
            dataframe of paired fwd and rev peaks
        dist: int, default: 50
            +- distance to be considered from {pos} to fetch the coverage
        gaussianSD: int, default: 10
            standard deviation for gaussian filtering
        operation: numpy function, default: np.sum
            function to perform on coverage, eg: 
            {np.sum, np.max, np.min, np,mean..} or
            None, to return the coverage itself, for fwd and rev strand 
            combined based on direction of peaks.
        cols1: list, default ["chr_1","pos_1"]
            list of columns name for chromosome and position of the peaks in 
            first file
        cols2: list, default ["chr_2","pos_2"]
            list of columns name for chromosome and position of the peaks in 
            second file
        distCol: str, default dist
            name of the column of distance between the fwd and rev peaks,
            only used when operation is None
        
        OUTPUT
        ------
        ls: 2d numpy array/dict
    """
    if operation is None:
        ls = []
        for i,j,c1,c2,dst in zip(peaksPairDF[cols1[1]], 
                                 peaksPairDF[cols2[1]], 
                                 peaksPairDF[cols1[0]], 
                                 peaksPairDF[cols2[0]], 
                                 peaksPairDF[distCol]
                                ):
            peakCenter = (i+j)//2
            r1 = FetchRegionCoverage(bbiFilePointerFwd, 
                                     c1, 
                                     peakCenter, 
                                     dist=dist, 
                                     gaussianSD=gaussianSD
                                    )
            r2 = FetchRegionCoverage(bbiFilePointerRev, 
                                     c2, 
                                     peakCenter, 
                                     dist=dist, 
                                     gaussianSD=gaussianSD
                                    )
            if dst < 0:
                ls.append(np.hstack((r1[:dist], 
                                     r2[dist:]
                                    )
                                   )
                         )
            else:
                ls.append(np.hstack((r2[:dist], 
                                     r1[dist:]
                                    )
                                   )
                         )
        ls = np.array(ls)
    else:
        ls = {"fwd":[], "rev":[]}
        for i,j,c1,c2 in zip(peaksPairDF[cols1[1]], 
                             peaksPairDF[cols2[1]], 
                             peaksPairDF[cols1[0]], 
                             peaksPairDF[cols2[0]]
                            ):
            r1 = FetchRegionCoverage(bbiFilePointerFwd, 
                                     c1, 
                                     i, 
                                     dist=dist, 
                                     gaussianSD=gaussianSD
                                    )
            r2 = FetchRegionCoverage(bbiFilePointerRev, 
                                     c2, 
                                     j, 
                                     dist=dist, 
                                     gaussianSD=gaussianSD
                                    )
#             ls.append((operation(abs(r1)),operation(abs(r2))))
            ls["fwd"].append(operation(abs(r1)))
            ls["rev"].append(operation(abs(r2)))
    return(ls)

## this function is bit improved version of FetchRegionCoverageAll since it returns a dictionary instead of just list or array 
def FetchIntervalCoverageAll(bbiFilePointerFwd, 
                             bbiFilePointerRev, 
                             peaksPairDF, 
                             gaussianSD=10, 
                             operation=np.sum,
                             cols=["chrom", "start", "end"]
                            ):
    """
        fetch the coverage from {bbiPointerFileFwd} and {bbiPointerFileRev} 
        for all the intervals in the peaksPairDF, and filter the data with a 
        gaussian filter.
        
        PARAMETERS
        ----------
        bbiFilePointerFwd: pointer to an bbi opened bigWig file
        bbiFilePointerRev: pointer to an bbi opened bigWig file
        peaksPairDF: pandas dataframe
            dataframe with {chrom, start, end} columns
        gaussianSD: int, default: 10
            standard deviation for gaussian filtering
        operation: numpy function, default: np.sum
            function to perform on coverage, eg: 
            {np.sum, np.max, np.min, np,mean..}
        cols: list, default ["chrom", "start", "end"]
            list of columns name for chromosome and positions of the peaks

        OUTPUT
        ------
        ls: dict
            dictionary with {fwd, rev} coverage columns
    """
    ls = {"fwd":[], "rev":[]}
    for i,j,c in zip(peaksPairDF[cols[1]], 
                     peaksPairDF[cols[2]], 
                     peaksPairDF[cols[0]]
                    ):
        r1 = FetchIntervalCoverage(bbiFilePointerFwd, 
                                   c, 
                                   i-gaussianSD, 
                                   j+gaussianSD, 
                                   gaussianSD=gaussianSD
                                  ) ## adding the SD value because due to filterization
        r2 = FetchIntervalCoverage(bbiFilePointerRev, 
                                   c, 
                                   i-gaussianSD, 
                                   j+gaussianSD, 
                                   gaussianSD=gaussianSD
                                  ) ## it can call a peak at least SD distance apart
        ls["fwd"].append(operation(abs(r1)))
        ls["rev"].append(operation(abs(r2)))
    ls["fwd"] = np.array(ls["fwd"])
    ls["rev"] = np.array(ls["rev"])
    return(ls)

def MergeReplicates(sampleList, 
                    startDist=50, 
                    endDist=50
                   ):
    """
        To merge biological replicates into single dataframe.
        It finds all the overlapping peaks first, then output only those that 
        are in +- {startDist} and {endDist} from the start and end position 
        respectively. And it performs that iteratively on all files in the list
        
        PARAMETERS
        ----------
        sampleList: list
            list of sample dataframes
        startDist: int, default 50
            maximum allowed distance for start positions of the peaks
        endDist: int, default 50
            maximum allowed distance for end positions of the peaks
        OUTPUT
        ------
        pandas dataframe
    """
    f1 = pd.read_csv(sampleList[0], sep="\t")[["chrom", 
                                               "start", 
                                               "end"]
                                             ]

    if len(sampleList) == 0:
        print("list is empty!")
        return(0)
    if len(sampleList) > 1:
        for sample in sampleList[1:]:
            f2 = pd.read_csv(sample, sep="\t")[["chrom", 
                                                "start", 
                                                "end"]
                                              ]
            if len(f1) < len(f2):
                f1 = bf.closest(f1, 
                                f2, 
                                suffixes=("_1","_2")).dropna().query("distance == 0", 
                                                                     engine="python")
            else:
                f1 = bf.closest(f2, 
                                f1, 
                                suffixes=("_1","_2")).dropna().query("distance == 0", 
                                                                     engine="python")
            f1 = f1.assign(s_dist=abs(f1["start_1"]-f1["start_2"]),
                           c_dist=abs(np.mean(f1[["start_1","end_1"]], 
                                              axis=1)-np.mean(f1[["start_2","end_2"]], 
                                                              axis=1)),
                           e_dist=abs(f1["end_1"]-f1["end_2"]))
            f1 = f1.query(f"s_dist <= {startDist} & e_dist <= {endDist}", 
                          engine="python")
            
            f1 = f1.assign(start=(f1["start_1"]+f1["start_2"])//2, 
                           end=(f1["end_1"]+f1["end_2"])//2)
            f1 = f1[["chrom_1", 
                     "start", 
                     "end"]
                   ].rename(columns={"chrom_1":"chrom"})
        return(f1)
    elif len(sampleList) == 1:
        return(f1)


def PlotPeaksDistHist(overlappingPeaksDF, 
                      distCol="dist", 
                      ax=None, 
                      bins=100, 
                      **kwargs
                     ):
    """
        To plot the distribution of distance between fwd and rev peaks
        
        PARAMETERS
        ----------
        overlappingPeaksDF: pandas dataframe
            dataframe with overlapping peaks
        distCol: str, default dist
            column name for distances
        ax: axis object, default None
            matplotlib axis object
        bins: int, default 100
            bins for the histogram
        **kwargs: kwargs for the histogram
        
        OUTPUT
        ------
        matplotlib axis object
    """
    if ax is None:
        ax = plt.gca()
    ax.hist(overlappingPeaksDF[distCol], 
            bins=bins, 
            **kwargs
           )
    return(ax)

def PlotPeaksHeight2DHist(overlappingPeaksDF, 
                          heightCol1="peak_heights_1", 
                          heightCol2="peak_heights_2", 
                          ax=None, 
                          bins=100, 
                          **kwargs 
                         ):
    """
        To plot the 2D histogram of fwd vs rev peaks' heights
        
        PARAMETERS
        ----------
        overlappingPeaksDF: pandas dataframe
            dataframe with overlapping peaks
        heightCol1: str, default peak_heights_1
            column name for heights for x-axis
        heightCol2: str, default peak_heights_2
            column name for heights for y-axis
        ax: axis object, default None
            matplotlib axis object
        bins: int, default 100
            bins for the histogram
        **kwargs: kwargs for the histogram
        
        OUTPUT
        ------
        matplotlib axis object
    """
    if ax is None:
        ax = plt.gca()
    ax.hist2d(np.log10(overlappingPeaksDF[heightCol1]), 
              np.log10(overlappingPeaksDF[heightCol2]), 
              bins=bins, 
              **kwargs
             )
    return(ax)

def PlotPeaksProminence2DHist(overlappingPeaksDF, 
                              prominenceCol1="prominences_1", 
                              prominenceCol2="prominences_2", 
                              ax=None, 
                              bins=100, 
                              **kwargs 
                             ):
    """
        To plot the 2D histogram of fwd vs rev peaks' prominences
        
        PARAMETERS
        ----------
        overlappingPeaksDF: pandas dataframe
            dataframe with overlapping peaks
        prominenceCol1: str, default peak_prominences_1
            column name for prominences for x-axis
        prominenceCol2: str, default peak_prominences_2
            column name for prominences for y-axis
        ax: axis object, default None
            matplotlib axis object
        bins: int, default 100
            bins for the histogram
        **kwargs: kwargs for the histogram
        
        OUTPUT
        ------
        matplotlib axis object
    """
    if ax is None:
        ax = plt.gca()
    ax.hist2d(np.log10(overlappingPeaksDF[prominenceCol1]), 
              np.log10(overlappingPeaksDF[prominenceCol2]), 
              bins=bins, 
              **kwargs
             )
    return(ax)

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

def PlotAllPossibleHistogramsForOverlappingPeaks(overlappingPeaksDF, 
                                                 bins=100, 
                                                 ax=None, 
                                                 distKwargsDict={}, 
                                                 heightKwargsDict={}, 
                                                 promKwargsDict={}
                                                ):
    """
        Plot 3 histograms for overlapping peaks:
        1) distance histogram, using PlotPeaksDistHist()
        2) heights 2d histogram, using PlotPeaksHeight2DHist()
        3) prominences 2d histogram, using PlotPeaksProminence2DHist()
        
        PARAMETERS
        ----------
        overlappingPeaksDF: pandas dataframe
            dataframe with overlapping peaks
        bins: int, default 100
            bins for the histogram
        ax: axis object, default None
            matplotlib axis object
        distKwargsDict: dict, default {}
            kwargs dict for the distance histogram
        heightKwargsDict: dict, default {}
            kwargs dict for the height 2D histogram
        promKwargsDict: dict, default {}
            kwargs dict for the prominence 2D histogram
        OUTPUT
        ------
        matplotlib axis object
    """
    if ax is None:
        ax = plt.gca()
    
    PlotPeaksDistHist(overlappingPeaksDF, 
                      ax=ax[0], 
                      bins=bins, 
                      **distKwargsDict
                     )
    PlotPeaksHeight2DHist(overlappingPeaksDF, 
                          ax=ax[1], 
                          bins=bins, 
                          **heightKwargsDict
                         )
    PlotPeaksProminence2DHist(overlappingPeaksDF, 
                              ax=ax[2], 
                              bins=bins, 
                              **promKwargsDict
                             )
    return(ax)

def PlotCoverageStats(overlappingDF, 
                      ax=None, 
                      **kwargs
                     ):
    """
        Plot coverage statistics like: rev and fwd strand coverage comparison 
        bwtween WT and KO or replicates (plot 1 and 2 respectively), and plots 
        of rev and fwd strand coverage ratio or log2-fold change (3 and 4 plot 
        respectively).
        
        NOTE: overlappingDF must have columns:
            {rev_cov_1, fwd_cov_1, rev_cov_2, fwd_cov_2}
        
        PARAMETERS
        ----------
        overlappingDF : pandas dataframe
            dataframe with overlapping peaks position and coverage
        ax : matplotlib axis object, default: None
        kwargs : doesn't do any thing currently
        
        OUTPUT
        ------
        ax : matplotlib axis object
    """
    if ax is None:
        ax = plt.gca()
    bins=100
    vmax=100
    ax[0].hist2d(np.log10(overlappingDF["rev_cov_1"].astype(float)), 
                 np.log10(overlappingDF["rev_cov_2"].astype(float)), 
                 bins=bins, 
                 vmax=vmax
                )
    ax[1].hist2d(np.log10(overlappingDF["fwd_cov_1"].astype(float)), 
                 np.log10(overlappingDF["fwd_cov_2"].astype(float)), 
                 bins=bins, 
                 vmax=vmax
                )
    
#     ax[0].scatter(np.log10(overlappingDF["rev_cov_1"].astype(float)),np.log10(overlappingDF["rev_cov_2"].astype(float)),alpha=0.5);
#     ax[0].axline((0, 0), slope=1, color="black", linestyle=(0, (5, 5)))
#     ax[1].scatter(np.log10(overlappingDF["fwd_cov_1"].astype(float)),np.log10(overlappingDF["fwd_cov_2"].astype(float)),alpha=0.5);
#     ax[1].axline((0, 0), slope=1, color="black", linestyle=(0, (5, 5)))
    
    ax[2].hist(np.log2(overlappingDF["rev_cov_1"].astype(float)/overlappingDF["rev_cov_2"].astype(float)), 
               bins=100
              )
    ax[2].axvline(color="black", linestyle=(0, (5, 5)))
    ax[3].hist(np.log2(overlappingDF["fwd_cov_1"].astype(float)/overlappingDF["fwd_cov_2"].astype(float)), 
               bins=100
              )
    ax[3].axvline(color="black", linestyle=(0, (5, 5)))
    return(ax)

################# Ensembl Data Acquisition #################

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

def GetTranscriptsFromEnsembl(ensemblReleasePointer):
    """
        To get coordinates of all the transcripts in the ensemble release that 
        pointer points to
        
        PARAMETERS
        ----------
        ensemblReleasePointer : pointer to ensemble release
            eg: pyensembl.EnsemblRelease(67,species="mouse")

        OUTPUT
        ------
        pandas dataframe
            transcripts dataframe
    
    """
    genes_ = ensemblReleasePointer.transcripts()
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

################# Ensembl Data Acquisition #################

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