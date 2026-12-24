// <copyright file="AssertHelper.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>

namespace NumericsLab;

/// <summary>
/// Provides helper methods for evaluating numerical accuracy.
/// </summary>
public static class AssertHelper
{
    /// <summary>
    /// Calculate the logarithm of the relative error LRE.
    /// (see http://www.amstat.org/publications/jse/example_projects/proj2.html).
    /// </summary>
    /// <param name="actualValue">Computed value.</param>
    /// <param name="expectedValue">Expected Value.</param>
    /// <returns>The logarithm of the relative error LRE.</returns>
    public static double LogarithmOfRelativeError(
        double actualValue, double expectedValue)
    {
        if (actualValue == expectedValue)
        {
            return 15.0;
        }

        if (expectedValue == 0.0)
        {
            // return LAR (Log of Absolute Error)
            double logarithmOfAbsoluteError =
                -Math.Log10(Math.Abs(actualValue));
            if (logarithmOfAbsoluteError > 15.0)
            {
                logarithmOfAbsoluteError = 15.0;
            }

            return logarithmOfAbsoluteError;
        }

        if ((actualValue / expectedValue > 2.0) ||
            ((!actualValue.Equals(0.0)) && (expectedValue / actualValue > 2.0)))
        {
            return 0.0;
        }

        double diff = actualValue - expectedValue;
        double absExpectedValue = Math.Abs(expectedValue);
        double logarithmOfRelativeError =
            -Math.Log10(Math.Abs(diff) / absExpectedValue);
        if (logarithmOfRelativeError < 1)
        {
            logarithmOfRelativeError = 0.0;
        }
        else if (logarithmOfRelativeError > 15.0)
        {
            logarithmOfRelativeError = 15.0;
        }

        return logarithmOfRelativeError;
    }
}