import pandas as pd
import matplotlib.pyplot as plt
import scipy.stats as stats
import numpy as np

__author__ = "David Degnan"

def make_plate_groups(self):
    '''Assigns plate groups based on the chemical, concentration, plate, and endpoint. 
    Used in filtering functions. This step should be completed after all pre-processing steps are finished. 
    This is pertinent to data collected on plates with wells (BinaryClass and LPRClass). Cases where 
    there are no plates (ProportionalClass and ContinuousClass) have a variable assigned called
    "NoClass". This does not disrupt any functionality, and prevents duplicative code.
    '''

    # If the data is BinaryClass where plate and well information is available, do the following
    if hasattr(self, "value"):
       
        # Keep just the required columns 
        pre_plate_groups = self.df[[self.chemical, self.concentration, self.plate, self.endpoint, self.value]]

        # Make a grouped data frame
        grouped_plate_groups = pre_plate_groups.groupby(by = [self.chemical, self.concentration, self.plate, self.endpoint], as_index = False)
            
        # Get the number of samples per group
        num_tot_samples = grouped_plate_groups.size().rename(columns = {"size": "bmdrc.num.tot"})

        # Get the number of non-na samples per groups
        num_nonna = grouped_plate_groups.count().rename(columns = {"value": "bmdrc.num.nonna"})

        # Get the number affected
        num_affected = grouped_plate_groups.sum().rename(columns = {"value": "bmdrc.num.affected"})

        # Merge to create missingness dataframe
        self.plate_groups = pd.merge(pd.merge(num_tot_samples, num_nonna), num_affected)

    # Else the data is ProportionalClass
    else:

        # Keep just the required columns 
        self.plate_groups = self.df[[self.chemical, self.concentration, self.plate, self.endpoint, self.response]]

    # Create IDs of chemical.id, plate.id, and endpoint in plate_groups 
    self.plate_groups["bmdrc.Plate.ID"] = self.plate_groups[self.chemical].astype(str) + " " + \
                                            self.plate_groups[self.plate].astype(str) + " " + \
                                            self.plate_groups[self.endpoint].astype(str)
    
    # Create endpoint groups 
    self.plate_groups["bmdrc.Endpoint.ID"] = self.plate_groups[self.chemical].astype(str) + " " + \
                                            self.plate_groups[self.endpoint].astype(str) 

    # Add a filtered status
    self.plate_groups["bmdrc.filter"] = "Keep"

    # Add a filtered reason status 
    self.plate_groups["bmdrc.filter.reason"] = ""
        
def __negative_control_plot(neg_control_df: pd.DataFrame):
    '''Build the negative control diagnostic plot. Support function for the filter modules.
    
    Parameters
    ----------
    neg_control_df : pd.DataFrame
        A pandas DataFrame containing the negative control responses and their filter status.
    '''

    fig = plt.figure(figsize = (10, 5))

    colors = {'Keep':'steelblue', 'Remove':'firebrick'}
    color_choices = neg_control_df["Filter"].apply(lambda x: colors[x])
    labels = list(colors.keys())
    handles = [plt.Rectangle((0,0),1,1, color=colors[label]) for label in labels]

    plt.bar(x = [x for x in range(len(neg_control_df))], height = neg_control_df["Count"], 
            edgecolor = "black", tick_label = np.round(neg_control_df["Response"], 4),
            color = color_choices, label = neg_control_df["Filter"])
    plt.title("Counts of proportional responses per plate, endpoint, and chemical group")
    plt.xlabel("Proportional response in negative controls")
    plt.ylabel("Count")
    plt.legend(handles, labels)
    plt.xticks(rotation = 90)

    return(fig)

def negative_control(self, percentage: float, apply: bool, diagnostic_plot: bool):
    '''Filters plates with unusually high expression in the controls. 

    Parameters
    -----------
    percentage : float
        A float between 0 and 100 indicating the percentage of phenotypic expression in the controls that is permissable. Default is 50. 
    
    apply : bool
        A boolean to determine whether to apply the filter. Default is False.
    
    diagnostic_plot : bool
        A boolean to determine whether to make a diagnostic plot if apply is False. Default is False.
    '''

    ##################
    ## CHECK INPUTS ##
    ##################
    
    # Check that percentage is in the right range 
    if percentage < 0 or percentage > 100:
        print("percentage must be between 0 and 100.")
        percentage = 50
    
    # Let the user know they picked a small value, but that it is acceptable. 
    if (percentage < 1):
        print("percentage should range from 0-100, as in 0-100%. This value will be a very small percentage.")

    ##############################
    ## MAKE GROUPS IF NECESSARY ##
    ##############################

    try:
        self.plate_groups
    except AttributeError:
        make_plate_groups(self)
    
    ###############################
    ## CREATE DIAGNOSTIC SUMMARY ##
    ###############################

    # Extract negative controls 
    NegControls = self.plate_groups[self.plate_groups[self.concentration] == 0].copy()

    # Calculate responses in negative controls
    NegControlRes = (
        pd.DataFrame((NegControls["bmdrc.num.affected"] / NegControls["bmdrc.num.nonna"]))
        .value_counts()
        .rename_axis("Response")
        .reset_index()
        .rename(columns = {"count":"Count"})
        .sort_values(by = ["Response"])
        .reset_index(drop=True)
    )
    
    # Multiply Response by 100 to make it a percentage
    NegControlRes["Response"] = NegControlRes["Response"] * 100

    # Set all values to be kept 
    NegControlRes["Filter"] = "Keep"

    # Determine what values will be removed
    NegControlRes.loc[NegControlRes["Response"] >= percentage, "Filter"] = "Remove"

    # Always make the backend data frame 
    self.filter_negative_control_df = NegControlRes
    self.filter_negative_control_thresh = percentage
    self.filter_negative_control_plot = __negative_control_plot(NegControlRes)

    #######################
    ## RETURN DIAGNOSTIC ##
    #######################

    if apply == False:
        if diagnostic_plot == False:
            plt.close(self.filter_negative_control_plot)
    
    #############################
    ## OTHERWISE, APPLY FILTER ##
    #############################

    else:

        # Get plate IDs
        NegControls["Response"] = NegControls["bmdrc.num.affected"] / NegControls["bmdrc.num.nonna"]        
        Plates = NegControls[NegControls["Response"] >= (percentage/100)]["bmdrc.Plate.ID"].tolist()

        # Apply filter
        self.plate_groups.loc[self.plate_groups["bmdrc.Plate.ID"].isin(Plates), "bmdrc.filter"] = "Remove"
        self.plate_groups.loc[self.plate_groups["bmdrc.Plate.ID"].isin(Plates), "bmdrc.filter.reason"] =  \
            self.plate_groups.loc[self.plate_groups["bmdrc.Plate.ID"].isin(Plates), "bmdrc.filter.reason"] + " negative_control_filter"
        

def __negative_control_plot_continuous(neg_counts: pd.DataFrame):
    '''Builds the negative control diagnostic plot for continuous data.

    Parameters
    ----------
    neg_counts : pd.DataFrame
        A data frame containing the counts of chemical and endpoint combinations and their filter status.
    '''

    fig = plt.figure(figsize = (10, 5))

    colors = {'Keep':'steelblue', 'Remove':'firebrick'}
    color_choices = neg_counts["Filter"].apply(lambda x: colors[x])
    labels = list(colors.keys())
    handles = [plt.Rectangle((0,0),1,1, color=colors[label]) for label in labels]

    plt.bar(x = neg_counts["Filter"], height = neg_counts["Count"], 
            edgecolor = "black", color = color_choices)

    plt.title("Counts of chemical & endpoint combinations that pass/fail the negative control filter")
    plt.ylabel("Count")
    plt.legend(handles, labels)
    
    return(fig)

def negative_control_continuous(self, apply: bool, diagnostic_plot: bool):
    '''Removes continuous data points where the range of the maximum non-control response minus the minimum
    non-control response is less than the 95% confidence interval of the negative response.

    Parameters 
    -----------
    apply : bool
        A boolean to determine whether the filter should be applied. Default is False.
    diagnostic_plot : bool
        A boolean to determine whether to return a diagnostic plot if apply is False. Default is False.
    '''

    ##############################
    ## MAKE GROUPS IF NECESSARY ##
    ##############################

    try:
        self.plate_groups
    except AttributeError:
        make_plate_groups(self)

    ######################
    ## HELPER FUNCTIONS ##
    ######################

    def __calc_95_ci(group):
        '''Helper function to calculate 95% confidence intervals for a group of measurements.'''

        values = group[self.response] 
        n = len(values)
        mean = values.mean()
        sem = values.sem()
        
        # t-based 95% CI (appropriate for small sample sizes)
        t_crit = stats.t.ppf(0.975, df = n-1)
        ci_lower = mean - t_crit * sem
        ci_upper = mean + t_crit * sem
        ci_width = ci_upper - ci_lower
        
        return pd.Series({
            "mean": mean,
            "std": values.std(),
            "n": n,
            "ci_lower": ci_lower,
            "ci_upper": ci_upper,
            "ci_width": ci_width
        })
    
    def __mean_range(group):
        '''Helper function to return the range from the max to the minimum mean for a group of measurements.'''

        # This will be the mean values for each concentration within the group
        values = group[self.response]
        mean_range = values.max() - values.min()
        return(mean_range)

    ###############################    
    ## CREATE DIAGNOSTIC SUMMARY ##
    ###############################

    # Get control confidence intervals
    control_ranges = self.plate_groups[self.plate_groups[self.concentration] == 0].groupby("bmdrc.Endpoint.ID").apply(__calc_95_ci)

    # Get the mean range for each endpoint and merge with control confidence intervals
    mean_ranges = (
        self.plate_groups[self.plate_groups[self.concentration] != 0]
        .groupby(["bmdrc.Endpoint.ID", self.concentration])[[self.response]]
        .mean()
        .reset_index()
        .groupby("bmdrc.Endpoint.ID")
        .apply(__mean_range)
        .reset_index(name = "mean_range")
    )

    # Merge datasets together and determine whether to keep or remove based on whether the mean range is greater than the confidence interval width
    NegControlRes = mean_ranges.merge(control_ranges, left_on = "bmdrc.Endpoint.ID", right_index = True).assign(Filter = lambda x: x["mean_range"] > x["ci_width"])
    NegControlRes["Filter"] = ["Keep" if x else "Remove" for x in NegControlRes["Filter"]]

    # Now make the summary counts for the table and diagnostic plot
    NegCounts = NegControlRes["Filter"].value_counts().reset_index().rename(columns = {"count": "Count"})

    # Save the counts
    self.filter_negative_control_df = NegCounts
    self.filter_negative_control_plot = __negative_control_plot_continuous(NegCounts)

    #######################
    ## RETURN DIAGNOSTIC ##
    #######################

    if apply == False:
        if diagnostic_plot == False:
            plt.close(self.filter_negative_control_plot)
    
    #############################
    ## OTHERWISE, APPLY FILTER ##
    #############################

    else:

        # Get bmdrc endpoint IDs to remove      
        Endpoints = NegControlRes[NegControlRes["Filter"] == "Remove"]["bmdrc.Endpoint.ID"].tolist()

        # Apply filter
        self.plate_groups.loc[self.plate_groups["bmdrc.Endpoint.ID"].isin(Endpoints), "bmdrc.filter"] = "Remove"
        self.plate_groups.loc[self.plate_groups["bmdrc.Endpoint.ID"].isin(Endpoints), "bmdrc.filter.reason"] =  \
            self.plate_groups.loc[self.plate_groups["bmdrc.Endpoint.ID"].isin(Endpoints), "bmdrc.filter.reason"] + " negative_control_filter"

def __min_concentration_plot(min_concentration_df: pd.DataFrame):
    '''Builds the minimum concentration diagnostic plot.

    Parameters
    ----------
    min_concentration_df : pd.DataFrame
        A data frame containing the counts of chemical and endpoint combinations and their filter status.
    '''

    fig = plt.figure(figsize = (10, 5))

    colors = {'Keep':'steelblue', 'Remove':'firebrick'}
    color_choices = min_concentration_df["Filter"].apply(lambda x: colors[x])
    labels = list(colors.keys())
    handles = [plt.Rectangle((0,0),1,1, color=colors[label]) for label in labels]

    # Turn off auto-display of plots
    plt.ioff()

    plt.bar(x = [x for x in range(len(min_concentration_df))], height = min_concentration_df["Count"], 
            edgecolor = "black", tick_label = min_concentration_df["NumConc"],
            color = color_choices, label = min_concentration_df["Filter"])
    plt.title("Counts of the number of concentrations per chemical and endpoint")
    plt.xlabel("Number of Concentrations")
    plt.ylabel("Total")
    plt.legend(handles, labels)

    return(fig)

def min_concentration(self, count: int, apply: bool, diagnostic_plot: bool): 
    '''Filters endpoints without enough concentration measurements. This count does not include
    the baseline/control measurement of a concentration of 0. 

    Parameters
    ----------
    count : int
        An integer indicating the minimum number of concentrations an endpoint and chemical combination needs. Default is 3. 
    apply : bool
        A boolean to indicate whether the filter should be applied. Default is False. 
    diagnostic_plot : bool
        A boolean to determine whether to make a diagnostic plot if apply is False. Default is False.
    '''

    ##################
    ## CHECK INPUTS ##
    ##################
    
    # Count must be 1 or larger
    if count < 1:
        print("count must be at least 1.")
        count = 1

    ##############################
    ## MAKE GROUPS IF NECESSARY ##
    ##############################

    try:
        self.plate_groups
    except AttributeError:
        make_plate_groups(self)

    ###############################
    ## CREATE DIAGNOSTIC SUMMARY ##
    ###############################

    # Pull plate groups and remove all 0's 
    PlateGroupsNonZero = self.plate_groups[self.plate_groups[self.concentration] != 0]

    # Get a count per concentration group
    ConcCount = (
        PlateGroupsNonZero
        .loc[PlateGroupsNonZero["bmdrc.filter"] == "Keep", ["bmdrc.Endpoint.ID", self.concentration]]
        .groupby("bmdrc.Endpoint.ID")
        .nunique()
        .reset_index()
        .rename(columns = {self.concentration:"NumConc"})
    )

    # Get summary counts of counts
    ConcCountSum = ConcCount["NumConc"].value_counts().reset_index().rename(columns = {"count":"Count"}).sort_values(["NumConc"])

    # Keep all by default
    ConcCountSum["Filter"] = "Keep"

    # Apply filter threshold
    ConcCountSum.loc[ConcCountSum["NumConc"] < count, "Filter"] = "Remove"

    # Add summary filter to object
    self.filter_min_concentration_df = ConcCountSum.sort_values("NumConc", ascending = False).reset_index(drop = True)
    self.filter_min_concentration_thresh = count
    self.filter_min_concentration_plot = __min_concentration_plot(ConcCountSum)

    #######################
    ## RETURN DIAGNOSTIC ##
    #######################

    if apply == False:
        if diagnostic_plot == False:
            plt.close(self.filter_min_concentration_plot)

    #############################
    ## OTHERWISE, APPLY FILTER ##
    #############################

    else:

        # Get list of endpoints to remove
        EndpointRemoval = ConcCount.loc[ConcCount["NumConc"] < count, "bmdrc.Endpoint.ID"].tolist()

        self.plate_groups.loc[self.plate_groups["bmdrc.Endpoint.ID"].isin(EndpointRemoval), "bmdrc.filter"] = "Remove"
        self.plate_groups.loc[self.plate_groups["bmdrc.Endpoint.ID"].isin(EndpointRemoval), "bmdrc.filter.reason"] = \
            self.plate_groups.loc[self.plate_groups["bmdrc.Endpoint.ID"].isin(EndpointRemoval), "bmdrc.filter.reason"] + " min_concentration_filter"


def __correlation_score_plot(correlation_score: pd.DataFrame, threshold: float, between: bool = False):
    '''Plots the distribution of correlation scores and those that fall below, or outside, the threshold.

    Parameters
    ----------
    correlation_score : pd.DataFrame
        A DataFrame containing Spearman correlation scores and their filter status.

    threshold : float
        The correlation score threshold.

    between : bool, default False
        If True, marks both positive and negative thresholds; otherwise, marks the threshold.
    '''

    fig = plt.figure(figsize = (10, 5))

    # Fix bin sizes 
    the_bins = [x/100 for x in range(-100, 105, 5)]

    # Get counts a bin sizes
    k_counts, k_bins = np.histogram(correlation_score.loc[correlation_score["Filter"] == "Keep", "Spearman"], bins = the_bins)
    r_counts, r_bins = np.histogram(correlation_score.loc[correlation_score["Filter"] == "Remove", "Spearman"], bins = the_bins)

    # Turn off auto-display of plots
    plt.ioff()

    # Make plot
    plt.hist(k_bins[:-1], k_bins, weights = k_counts, color = "steelblue", label = "Keep", ec = "k")
    plt.hist(r_bins[:-1], r_bins, weights = r_counts, color = "firebrick", label = "Remove", ec = "k")

    # Create legend
    handles = [plt.Rectangle((0,0),1,1, color=c, ec = "k") for c in ["firebrick", "steelblue"]]
    labels= ["Remove", "Keep"]
    plt.legend(handles, labels)

    # Label axes
    plt.title("Counts of the spearman correlations for endpoint and chemical combinations")
    plt.xlabel("Spearman Correlation")  
    plt.ylabel("Count")

    # Add line at correlation
    if between:
        plt.axvline(x = abs(threshold), color = "red")
        plt.axvline(x = -1 * abs(threshold), color = "red")
    else:
        plt.axvline(x = threshold, color = "red")

    return(fig)

def correlation_score(self, score: float, apply: bool, diagnostic_plot: bool, direction: str = "below"): 
    '''Filters endpoints with low correlation score thresholds.

    Parameters
    ----------
    score : float, ranging from -1 to 1
        A threshold for the correlation score as a float (ranging from -1 to 1). Values outside this range are clamped to -1 or 1.
    apply : bool
        A boolean to determine whether the filter is applied to the data. Default is False. 
    diagnostic_plot : bool
        A boolean to determine whether to make a diagnostic plot if apply is False. Default is False.
    direction : str, either "below", "above", or "between", default "below"
        The direction in which correlation scores are filtered relative to the threshold.
        Whether the removed data should be "below" or "above" the threshold. Users may also specify
        "between" where values are removed between the threshold and -1 * the threshold.
    '''

    ##################
    ## CHECK INPUTS ##
    ##################
    
    # Score must be greater than -1 or less than 1
    if score < -1:
        score = -1
    elif score > 1:
        score = 1

    ##############################
    ## MAKE GROUPS IF NECESSARY ##
    ##############################

    try:
        self.plate_groups
    except AttributeError:
        make_plate_groups(self)

    ###############################
    ## CREATE DIAGNOSTIC SUMMARY ##
    ###############################

    # Pull plate groups
    CorScore = self.plate_groups

    # If the data is BinaryClass where plate and well information is available, do the following
    if hasattr(self, "value"):

        # First, only keep the values that aren't being filtered
        CorScore = CorScore.loc[CorScore["bmdrc.filter"] == "Keep", [self.concentration, "bmdrc.Endpoint.ID", "bmdrc.num.nonna", "bmdrc.num.affected"]]

        # Sum up counts
        CorScore = CorScore.groupby([self.concentration, "bmdrc.Endpoint.ID"]).sum().reset_index()

        # Calculate response
        CorScore["Response"] = CorScore["bmdrc.num.affected"] / CorScore["bmdrc.num.nonna"]

    else:

        # Calculate the response
        CorScore = CorScore.loc[CorScore["bmdrc.filter"] == "Keep", [self.concentration, "bmdrc.Endpoint.ID", self.response]].rename(columns = {self.response:"Response"})

    # Sort data.frame appropriately
    CorScore.sort_values(by = ["bmdrc.Endpoint.ID", self.concentration])

    # Calculate spearman correlations
    CorScore = CorScore[[self.concentration, "bmdrc.Endpoint.ID", "Response"]].groupby(["bmdrc.Endpoint.ID"]).corr(method = "spearman").unstack().iloc[:,1].reset_index()

    # Fix index issues 
    CorScore = CorScore.set_axis(["bmdrc.Endpoint.ID", "Spearman"], axis = 1)

    # Set NA values (cases of a consistent value across all wells) to 0
    CorScore.loc[np.isnan(CorScore["Spearman"]), "Spearman"] = 0

    # Set the filter to leep
    CorScore["Filter"] = "Keep"

    # Filter cases dependent on the user specified threshold (score) and direction (default is below)
    if direction == "below":
        CorScore.loc[CorScore["Spearman"] < score, "Filter"] = "Remove"
        between = False
    elif direction == "above":
        CorScore.loc[CorScore["Spearman"] > score, "Filter"] = "Remove"
        between = False
    elif direction == "between":
        CorScore.loc[((CorScore["Spearman"] < abs(score)) & (CorScore["Spearman"] > -1 * abs(score))), "Filter"] = "Remove"
        between = True
    else:
        raise ValueError(print(direction, " is not recognized as a valid input for direction. Currently only 'below', 'above', or 'between' are accepted."))

    # Add correlation summary object to object
    self.filter_correlation_score_df = CorScore
    self.filter_correlation_score_thresh = score
    self.filter_correlation_score_plot = __correlation_score_plot(CorScore, score, between)

    #######################
    ## RETURN DIAGNOSTIC ##
    #######################
    
    if apply == False:
        if diagnostic_plot == False:
            plt.close(self.filter_correlation_score_plot)

    #############################
    ## OTHERWISE, APPLY FILTER ##
    #############################

    else:

        # Get list of removals 
        removal_list = CorScore.loc[CorScore["Filter"] == "Remove", "bmdrc.Endpoint.ID"].tolist()

        # Remove values
        self.plate_groups.loc[self.plate_groups["bmdrc.Endpoint.ID"].isin(removal_list), "bmdrc.filter"] = "Remove"
        self.plate_groups.loc[self.plate_groups["bmdrc.Endpoint.ID"].isin(removal_list), "bmdrc.filter.reason"] = \
            self.plate_groups.loc[self.plate_groups["bmdrc.Endpoint.ID"].isin(removal_list), "bmdrc.filter.reason"] + " correlation_score_filter"
