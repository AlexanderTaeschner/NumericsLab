//--------------------------------------------------------------------------------
// <copyright file="SimpsonRule.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------------

namespace NumericsLab.Integration;

/// <summary>
/// Calculation of an integral using the extended Simpson rule.
/// </summary>
internal static class SimpsonRule
{
    /// <summary>
    /// Integrate the given multidimensionalFunction in the defined limits using
    /// the extended Simpsons rule.
    /// Algorithm taken from: [PTV2007].
    /// </summary>
    /// <param name="functionEvaluator">The function evaluator.</param>
    /// <param name="lowerLimit">Lower limit of the integration.</param>
    /// <param name="upperLimit">Upper limit of the integration.</param>
    /// <param name="precision">Desired fractional accuracy.</param>
    /// <returns>The result of the integration.</returns>
    internal static double Integrate(
        FunctionEvaluator functionEvaluator,
        double lowerLimit,
        double upperLimit,
        double precision)
    {
        const int MaximumIterations = 20;

        double oldResult = 0.0;
        double oldTemporaryResult = 0.0;
        int steps = 0;
        double currentResult = 0.0;

        for (int iterations = 0; iterations <= MaximumIterations; iterations++)
        {
            double temporaryResult = TrapeziumRule.NextIntegrationStep(functionEvaluator, lowerLimit, upperLimit, ref steps, ref currentResult);
            double result = ((4.0 * temporaryResult) - oldTemporaryResult) / 3.0;

            // we do at least 5 iteration in order to avoid spurious early
            // convergence
            if ((iterations > 5) &&
                ((Math.Abs(result - oldResult) <=
                  precision * Math.Abs(oldResult)) ||
                 ((result == 0.0) && (oldResult == 0.0))))
            {
                return result;
            }

            oldResult = result;
            oldTemporaryResult = temporaryResult;
        }

        throw new OverflowException(
            "Too many iterations in routine IntegrateUsingSimpsonRule!");
    }
}