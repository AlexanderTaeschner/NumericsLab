//------------------------------------------------------------------------------
// <copyright file="IntegrationMethods.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//------------------------------------------------------------------------------

namespace NumericsLab.Integration;

/// <summary>
/// Methods for integration of a functions.
/// </summary>
public enum IntegrationMethod
{
    /// <summary>
    /// Extended trapezoidal rule.
    /// </summary>
    TrapeziumRule,

    /// <summary>
    /// Extended Simpson's rule.
    /// </summary>
    SimpsonRule,

    /// <summary>
    /// Adaptive Simpson's rule.
    /// </summary>
    AdaptiveSimpsonRule,
}

/// <summary>
/// Integration of a given function.
/// </summary>
public static class IntegrationMethods
{
    /// <summary>
    /// Integrate the given function in the defined limits.
    /// </summary>
    /// <param name="integrand">Function to be integrated.</param>
    /// <param name="lowerLimit">Lower limit of the integration.</param>
    /// <param name="upperLimit">Upper limit of the integration.</param>
    /// <param name="precision">Desired fractional accuracy.</param>
    /// <param name="method">Integration method to be used.</param>
    /// <returns>The result of the integration.</returns>
    public static double Integrate(
        Func<double, double> integrand,
        double lowerLimit,
        double upperLimit,
        double precision,
        IntegrationMethod method)
    {
        double lowerBound = lowerLimit;
        double upperBound = upperLimit;
        double sign = 1.0;

        if (lowerLimit == upperLimit)
        {
            return 0.0;
        }

        if (lowerLimit > upperLimit)
        {
            lowerBound = upperLimit;
            upperBound = lowerLimit;
            sign = -1.0;
        }

        FunctionEvaluator functionEvaluator = new(integrand);
        double result = method switch
        {
            IntegrationMethod.TrapeziumRule => TrapeziumRule.Integrate(
                   functionEvaluator, lowerBound, upperBound, precision),
            IntegrationMethod.SimpsonRule => SimpsonRule.Integrate(
                    functionEvaluator, lowerBound, upperBound, precision),
            IntegrationMethod.AdaptiveSimpsonRule => AdaptiveSimpsonRule.Integrate(
                    functionEvaluator, lowerBound, upperBound, precision),
            _ => throw new ArgumentOutOfRangeException(nameof(method)),
        };
        return sign * result;
    }

    /// <summary>
    /// Integrate the given function in the defined limits.
    /// </summary>
    /// <param name="integrand2D">Function to be integrated.</param>
    /// <param name="lowerLimit1">Lower limits of the integration on first axis.</param>
    /// <param name="upperLimit1">Upper limits of the integration on first axis.</param>
    /// <param name="lowerLimit2">Lower limits of the integration on second axis.</param>
    /// <param name="upperLimit2">Upper limits of the integration on second axis.</param>
    /// <param name="precision">Desired fractional accuracy.</param>
    /// <param name="method">Integration method to be used.</param>
    /// <returns>The result of the integration.</returns>
    public static double Integrate(
        Func<double, double, double> integrand2D,
        double lowerLimit1,
        double upperLimit1,
        double lowerLimit2,
        double upperLimit2,
        double precision,
        IntegrationMethod method)
    {
        double OuterIntegrand(double argument1)
        {
            double InnerIntegrand(double argument2)
                => integrand2D(argument1, argument2);

            return Integrate(
                InnerIntegrand,
                lowerLimit2,
                upperLimit2,
                precision,
                method);
        }

        return Integrate(
            OuterIntegrand,
            lowerLimit1,
            upperLimit1,
            precision,
            method);
    }
}