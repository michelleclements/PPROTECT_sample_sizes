# PPROTECT\_sample\_sizes

Sample size calculations for PPROTECT

Performance metrics shown in the application are available in the file 'PPROTECT\_sample\_sizes.R' with the associated log file in 'log\_file.md'.



# Simulation

## Parameters

Parameters used in the simulation are:

1. **Ns**: number of participants in the trial. Adjust for loss to follow-up before function is called.
2. **group\_alloc**: the proportion of particiants allocated to each pattern. Must sum to 1. Length of this vector is the total number of patterns.
3. **M**: matrix showing how treatments are distributed within each pattern. Dimension is number of patterns x number of treatments.
4. **mu**: vector of assumed true treatment effects. Length of this vector is the total number of treatments.
5. **sigma**: assumed true standard deviation in the population. On the analysis scale.
6. **transform**: indicator for if transformation of mu is required. Ln used in this instance.
7. **high\_good**: indicator for if high values are considered good outcomes.
8. **n\_sim**: number of simulations to run for.
9. **margin**:largest difference between truly best treatment and treatment selected as top-ranked from the trial in each pattern considered acceptable (outcome for comparison.



## Simulation steps

Conceptual steps taken in the simulation are:

1. Create a dataset with Ns participants (rows) and assign each participant to a treatment/pattern using group\_alloc and matrix M. Participants within a pattern are equally likely to receive each treatment within that pattern. 
2. Add on the true treatment effects (mu) for each randomised treatment. Transformation will take place here if specified.
3. Sample on the true treatment effects (mu) using the assumed true standard deviation (sigma) to get the simulated outcome for each participant.
4. Analyse the simulated outcomes using a linear model with terms for pattern and treatment. Within each pattern, choose the treatment with the highest modelled outcome as the 'top-ranked' treatment. Extract the true value of the simulated 'top-ranked' treatment within each pattern from mu.
5. Compare the true value of the simulated 'top-ranked' treatment to the assumed true treatment effects (mu) to assess the proportional gain from random (average treatment effect within specified pattern) for the selected 'top-ranked' treatment and whether the true value of the selected 'top-ranked' treatment is within the margin from the assumed true best treatment. Average across all participants. 
6. Repeat for nsim



Notes: 

Simulation is  performed using matrix algebra rather than individual-based simulation - this gives the same results but is dramatically faster and is essential given the large number of sensitivity analyses (over 1000) performed to test robustness to assumptions. Consequently, total sample size may be conservatively very slightly smaller than specified so that there is balance of participants allocated to each treatment within each pattern. Averaging across participants is also done as a weighted average, weighted on number of participants in each pattern, which avoids having to do slower individual-based simulation while giving the same answer. 







