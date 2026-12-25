//--------------------------------------------------------------------------------------
// <copyright file="GoldenSectionSearch.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------------------

using NumericsLab.Integration;
using NumericsLab.Internals;

namespace NumericsLab.Optimization;

/// <summary>
/// Class used to find the minimum (or maximum) of a function using
/// the golden section search.
/// </summary>
public static class GoldenSectionSearch
{
    /// <summary>
    /// Find the minimum of the function in the specified interval.
    /// </summary>
    /// <param name="function">The user defined function.</param>
    /// <param name="lowerLimit">The lower limit of the search interval.</param>
    /// <param name="initialGuess">The initial guess.</param>
    /// <param name="upperLimit">The upper limit of the search interval.</param>
    /// <returns>The minimum of the function in the specified interval.</returns>
    public static double Minimize(
        Func<double, double> function,
        double lowerLimit,
        double initialGuess,
        double upperLimit)
    {
        FunctionEvaluator functionEvaluation =
            new(function, 1.0);

        double fupper = functionEvaluation.Evaluate(upperLimit);
        double flower = functionEvaluation.Evaluate(lowerLimit);
        double finitial = functionEvaluation.Evaluate(initialGuess);

        return finitial >= fupper
            ? throw new ArgumentException("f(upperLimit) <= f(initialGuess)")
            : finitial >= flower
                ? throw new ArgumentException("f(lowerLimit) <= f(initialGuess)")
                : Search(functionEvaluation, lowerLimit, initialGuess, upperLimit, 3.0e-8);
    }

    /// <summary>
    /// Find the maximum of the function in the specified interval.
    /// </summary>
    /// <param name="function">The user defined function.</param>
    /// <param name="lowerLimit">The lower limit of the search interval.</param>
    /// <param name="initialGuess">The initial guess.</param>
    /// <param name="upperLimit">The upper limit of the search interval.</param>
    /// <returns>The maximum of the function in the specified interval.</returns>
    public static double Maximize(
        Func<double, double> function,
        double lowerLimit,
        double initialGuess,
        double upperLimit)
    {
        FunctionEvaluator functionEvaluation =
            new(function, -1.0);

        double fupper = functionEvaluation.Evaluate(upperLimit);
        double flower = functionEvaluation.Evaluate(lowerLimit);
        double finitial = functionEvaluation.Evaluate(initialGuess);

        return finitial >= fupper
            ? throw new ArgumentException("f(upperLimit) <= f(initialGuess)")
            : finitial >= flower
                ? throw new ArgumentException("f(lowerLimit) <= f(initialGuess)")
                : Search(functionEvaluation, lowerLimit, initialGuess, upperLimit, MyMath.Epsilon);
    }

    /// <summary>
    /// Find the minimum of the function in the specified interval.
    /// </summary>
    /// <param name="functionEvaluation">The user defined function.</param>
    /// <param name="lowerLimit">The lower limit of the search interval.</param>
    /// <param name="initialGuess">The initial guess.</param>
    /// <param name="upperLimit">The upper limit of the search interval.</param>
    /// <param name="tolerance">The tolerance of the search.</param>
    /// <returns>The minimum of the function in the specified interval.</returns>
    private static double Search(
        FunctionEvaluator functionEvaluation,
        double lowerLimit,
        double initialGuess,
        double upperLimit,
        double tolerance)
    {
        const double GoldenRatio = 0.61803399;
        const double ConjugateGoldenRatio = 1.0 - GoldenRatio;

        double x0 = lowerLimit;
        double x3 = upperLimit;
        double x1, x2;
        if (Math.Abs(x3 - initialGuess) > Math.Abs(initialGuess - x0))
        {
            // initial Guess is nearer to x0 than to x3 => make it x1
            x1 = initialGuess;

            // insert new point between x1 and x3
            x2 = x1 + (ConjugateGoldenRatio * (x3 - x1));
        }
        else
        {
            x2 = initialGuess;
            x1 = x2 - (ConjugateGoldenRatio * (x2 - x0));
        }

        double y1, y2;
        while (Math.Abs(x3 - x0) > tolerance * (Math.Abs(x1) + Math.Abs(x2)))
        {
            y1 = functionEvaluation.Evaluate(x1);
            y2 = functionEvaluation.Evaluate(x2);

            if (y2 < y1)
            {
                x0 = x1;
                x1 = x2;
                x2 = (GoldenRatio * x2) + (ConjugateGoldenRatio * x3);
            }
            else
            {
                x3 = x2;
                x2 = x1;
                x1 = (GoldenRatio * x1) + (ConjugateGoldenRatio * x0);
            }
        }

        y1 = functionEvaluation.Evaluate(x1);
        y2 = functionEvaluation.Evaluate(x2);

        return y1 < y2 ? x1 : x2;
    }
}