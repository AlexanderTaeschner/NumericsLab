//--------------------------------------------------------------------------------------
// <copyright file="AdaptiveSimpsonRule.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------------------

using System.Diagnostics;

namespace NumericsLab.Integration;

/// <summary>
/// Calculation of an integral using the adaptive Simpson rule.
/// </summary>
internal static class AdaptiveSimpsonRule
{
    /// <summary>
    /// Integrate the given multidimensionalFunction in the defined limits using
    /// the adaptive Simpsons rule.
    /// Algorithm taken from: Gander, W. &amp; Gautschi, W.,
    /// Adaptive Quadrature -- Revisited, BIT Numerical Mathematics, 2000, 40, 84-101.
    /// </summary>
    /// <param name="functionEvaluator">The function evaluator used to evaluate the function.</param>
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
        if (lowerLimit == upperLimit)
        {
            return 0.0;
        }

        if (lowerLimit > upperLimit)
        {
            double integral = Integrate(functionEvaluator, upperLimit, lowerLimit, precision);
            return -integral;
        }

        const double Epsilon = 1.0e-16;

        double tolerance =
            (precision < 10.0 * Epsilon) ? 10.0 * Epsilon : precision;

        double[] arguments = [lowerLimit, (0.5 * lowerLimit) + (0.5 * upperLimit), upperLimit];
        double[] values1 = functionEvaluator.Evaluate(arguments);

        double valueAtLowerLimit = values1[0];
        double valueAtMiddle = values1[1];
        double valueAtUpperLimit = values1[2];

        double width = upperLimit - lowerLimit;

        arguments = new double[5];

        arguments[0] = lowerLimit + (0.9501 * width); // random values in range
        arguments[1] = lowerLimit + (0.2311 * width);
        arguments[2] = lowerLimit + (0.6068 * width);
        arguments[3] = lowerLimit + (0.4860 * width);
        arguments[4] = lowerLimit + (0.8913 * width);

        double[] values2 =
            functionEvaluator.Evaluate(arguments);

        double estimateOfIntegral =
            width / 8.0 * (values1.Sum() + values2.Sum());

        if (estimateOfIntegral == 0.0)
        {
            estimateOfIntegral = width;
        }

        estimateOfIntegral *= tolerance / Epsilon;

        if (estimateOfIntegral is >= float.MaxValue or <= float.MinValue)
        {
            throw new OverflowException("Integration diverged!");
        }

        bool terminated = false;
        return Step(
            functionEvaluator,
            tolerance,
            estimateOfIntegral,
            lowerLimit,
            upperLimit,
            valueAtLowerLimit,
            valueAtMiddle,
            valueAtUpperLimit,
            ref terminated);
    }

    /// <summary>
    /// Recursive multidimensionalFunction used to calculate the integral.
    /// </summary>
    /// <param name="functionEvaluator">The function evaluator used to evaluate the function.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <param name="estimateOfIntegral">The estimate of the integral.</param>
    /// <param name="lowerLimit">Current lower limit of the integration.</param>
    /// <param name="upperLimit">Current upper limit of the integration.</param>
    /// <param name="valueAtLowerLimit">Function value at the lower limit.</param>
    /// <param name="valueAtMiddle">Function value at the middle.</param>
    /// <param name="valueAtUpperLimit">Function value at the upper limit.</param>
    /// <param name="terminated">Indicates whether the integration has terminated due to machine precision limits.</param>
    /// <returns>The result of the integration.</returns>
    private static double Step(
        FunctionEvaluator functionEvaluator,
        double tolerance,
        double estimateOfIntegral,
        double lowerLimit,
        double upperLimit,
        double valueAtLowerLimit,
        double valueAtMiddle,
        double valueAtUpperLimit,
        ref bool terminated)
    {
        double middle = 0.5 * (lowerLimit + upperLimit);
        double stepSize = 0.25 * (upperLimit - lowerLimit);

        double[] arguments = [lowerLimit + stepSize, upperLimit - stepSize];
        double[] values = functionEvaluator.Evaluate(arguments);

        double valueAtLeftMiddle = values[0];
        double valueAtRightMiddle = values[1];

        double integral1 = stepSize / 1.5 *
            (valueAtLowerLimit + (4.0 * valueAtMiddle) + valueAtUpperLimit);
        double integral2 = stepSize / 3.0 * (valueAtLowerLimit +
            (4.0 * (valueAtLeftMiddle + valueAtRightMiddle)) +
            (2.0 * valueAtMiddle) + valueAtUpperLimit);

        integral1 = ((16.0 * integral2) - integral1) / 15.0;
        if ((Math.Abs(integral1 - integral2) <= Math.Abs(tolerance * estimateOfIntegral)) ||
            (middle <= lowerLimit) || (upperLimit <= middle))
        {
            if (((middle <= lowerLimit) || (upperLimit <= middle)) && (!terminated))
            {
                Debug.Fail("Interval contains no more machine number!");
                terminated = true;
            }

            return integral1;
        }

        return Step(functionEvaluator, tolerance, estimateOfIntegral, lowerLimit, middle, valueAtLowerLimit, valueAtLeftMiddle, valueAtMiddle, ref terminated) +
            Step(functionEvaluator, tolerance, estimateOfIntegral, middle, upperLimit, valueAtMiddle, valueAtRightMiddle, valueAtUpperLimit, ref terminated);
    }
}