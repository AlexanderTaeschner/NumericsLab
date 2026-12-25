//--------------------------------------------------------------------------
// <copyright file="IntervalFinder.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

namespace NumericsLab.RootFinding;

/// <summary>
/// Class used to find the root of a multidimensionalFunction.
/// </summary>
public static class IntervalFinder
{
    /// <summary>
    /// Find intervals which bracket a root of the specified function.
    /// </summary>
    /// <param name="function">The function.</param>
    /// <param name="lowerLimit">The lower limit.</param>
    /// <param name="upperLimit">The upper limit.</param>
    /// <param name="numberOfIntervals">The number of intervals.</param>
    /// <returns>The found intervals.</returns>
    public static List<double>[] Bracket(
        Func<double, double> function, double lowerLimit, double upperLimit, int numberOfIntervals)
    {
        List<double> lowerLimitList = [with(20)];
        List<double> upperLimitList = [with(20)];

        double stepSize = (upperLimit - lowerLimit) / numberOfIntervals;
        double currentArgument = lowerLimit;
        double functionLastStepValue = function(currentArgument);
        for (int i = 0; i < numberOfIntervals; i++)
        {
            double lastArgument = currentArgument;
            currentArgument = ((i + 1) * stepSize) + lowerLimit;
            double functionValueCurrentStep = function(currentArgument);
            if (functionLastStepValue * functionValueCurrentStep <= 0.0)
            {
                lowerLimitList.Add(lastArgument);
                upperLimitList.Add(currentArgument);
            }

            functionLastStepValue = functionValueCurrentStep;
        }

        return [lowerLimitList, upperLimitList];
    }

    /// <summary>
    /// Find interval which bracket a root of the specified function and
    /// is nearest to the lower limit.
    /// </summary>
    /// <param name="function">The function.</param>
    /// <param name="lowerLimit">The lower limit.</param>
    /// <param name="upperLimit">The upper limit.</param>
    /// <param name="numberOfIntervals">The number of intervals.</param>
    /// <returns>The found interval.</returns>
    public static List<double>[] BracketLowest(
        Func<double, double> function,
        double lowerLimit,
        double upperLimit,
        int numberOfIntervals)
    {
        List<double> lowerLimitList = [with(1)];
        List<double> upperLimitList = [with(1)];

        double stepSize = (upperLimit - lowerLimit) / numberOfIntervals;
        double currentArgument = lowerLimit;
        double functionLastStepValue = function(currentArgument);
        for (int i = 0; i < numberOfIntervals; i++)
        {
            double lastArgument = currentArgument;
            currentArgument = ((i + 1) * stepSize) + lowerLimit;
            double functionValueCurrentStep = function(currentArgument);
            if (functionLastStepValue * functionValueCurrentStep <= 0.0)
            {
                lowerLimitList.Add(lastArgument);
                upperLimitList.Add(currentArgument);
                break;
            }

            functionLastStepValue = functionValueCurrentStep;
        }

        return [lowerLimitList, upperLimitList];
    }

    /// <summary>
    /// Find interval which bracket a root of the specified function and
    /// is nearest to the upper limit.
    /// </summary>
    /// <param name="function">The function.</param>
    /// <param name="lowerLimit">The lower limit.</param>
    /// <param name="upperLimit">The upper limit.</param>
    /// <param name="numberOfIntervals">The number of intervals.</param>
    /// <returns>The found interval.</returns>
    public static List<double>[] BracketHighest(
        Func<double, double> function, double lowerLimit, double upperLimit, int numberOfIntervals)
    {
        List<double> lowerLimitList = [with(1)];
        List<double> upperLimitList = [with(1)];

        double stepSize = (upperLimit - lowerLimit) / numberOfIntervals;
        double currentArgument = upperLimit;
        double functionLastStepValue = function(currentArgument);
        for (int i = numberOfIntervals; i >= 1; i--)
        {
            double lastArgument = currentArgument;
            currentArgument = ((i - 1) * stepSize) + lowerLimit;
            double functionValueCurrentStep = function(currentArgument);
            if (functionLastStepValue * functionValueCurrentStep <= 0.0)
            {
                lowerLimitList.Add(currentArgument);
                upperLimitList.Add(lastArgument);
                break;
            }

            functionLastStepValue = functionValueCurrentStep;
        }

        return [lowerLimitList, upperLimitList];
    }
}