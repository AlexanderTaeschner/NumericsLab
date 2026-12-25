//--------------------------------------------------------------------------------
// <copyright file="TrapeziumRule.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------------

using NumericsLab.Internals;

namespace NumericsLab.Integration;

/// <summary>
/// Calculation of an integral using the extended trapezoidal rule.
/// </summary>
internal static class TrapeziumRule
{
    /// <summary>
    /// Integrate the given multidimensionalFunction in the defined limits using
    /// the extended trapezoidal rule.
    /// Algorithm taken from: [PTV2007].
    /// </summary>
    /// <param name="functionEvaluator">Wrapper around the function to be integrated.</param>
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
        int steps = 0;
        double currentResult = 0.0;

        for (int iterations = 0; iterations <= MaximumIterations; iterations++)
        {
            double result = NextIntegrationStep(functionEvaluator, lowerLimit, upperLimit, ref steps, ref currentResult);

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
        }

        throw new OverflowException(
            "Too many iterations in routine IntegrateUsingTrapeziumRule!");
    }

    /// <summary>
    /// Calculates the next refined step.
    /// </summary>
    /// <returns>The calculated integral.</returns>
    internal static double NextIntegrationStep(
        FunctionEvaluator functionEvaluator,
        double lowerLimit,
        double upperLimit,
        ref int iterations,
        ref double result)
    {
        iterations++;
        if (iterations == 1)
        {
            result = 0.5 * (upperLimit - lowerLimit) *
                (functionEvaluator.Evaluate(lowerLimit) +
                functionEvaluator.Evaluate(upperLimit));
        }
        else
        {
            int h = iterations - 2;
            int numberOfInteriorPoints = MyMath.Pow2(h);
            double inverseNumberOfInteriorPoints =
                1.0 / numberOfInteriorPoints;

            double delta =
                (upperLimit - lowerLimit) *
                inverseNumberOfInteriorPoints;

            double sum = 0.0;
            for (int j = 0; j < numberOfInteriorPoints; j++)
            {
                double x = lowerLimit + ((0.5 + j) * delta);
                sum += functionEvaluator.Evaluate(x);
            }

            result =
                0.5 * (result +
                ((upperLimit - lowerLimit) * sum *
                inverseNumberOfInteriorPoints));
        }

        return result;
    }
}