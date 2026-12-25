//--------------------------------------------------------------------------------------
// <copyright file="FunctionEvaluator.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------------------

using NumericsLab.Optimization;

namespace NumericsLab.Integration;

/// <summary>
/// Class used to evaluate function values.
/// </summary>
/// <remarks>
/// Initializes a new instance of the <see cref="FunctionEvaluator"/> class.
/// </remarks>
/// <param name="function">The function.</param>
public class FunctionEvaluator(Func<double, double> function)
{
    /// <summary>
    /// Dictionary used to access already calculated values.
    /// </summary>
    private readonly Dictionary<double, double> _dictionary = [with(1000)];

    /// <summary>
    /// List of calculated values.
    /// </summary>
    private readonly ListOfPoints? _list;

    /// <summary>
    /// Stores the scale factor.
    /// </summary>
    private readonly double _scaleFactor = 1.0;

    /// <summary>
    /// Initializes a new instance of the <see cref="FunctionEvaluator"/> class.
    /// </summary>
    /// <param name="function">The function.</param>
    /// <param name="list">The list used to store the calculated values.</param>
    public FunctionEvaluator(Func<double, double> function, ListOfPoints list)
        : this(function)
        => _list = list;

    /// <summary>
    /// Initializes a new instance of the <see cref="FunctionEvaluator"/> class.
    /// </summary>
    /// <param name="function">The function.</param>
    /// <param name="scaleFactor">The scale factor used to scale the return function values.</param>
    public FunctionEvaluator(Func<double, double> function, double scaleFactor)
        : this(function)
        => _scaleFactor = scaleFactor;

    /// <summary>
    /// Generates a list of data points.
    /// </summary>
    /// <param name="function">The function.</param>
    /// <param name="lowerLimit">The lower limit.</param>
    /// <param name="upperLimit">The upper limit.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>A list of data points.</returns>
    public static ListOfPoints GenerateListOfDataPoints(
        Func<double, double> function, double lowerLimit, double upperLimit, double tolerance)
    {
        ListOfPoints list = new();
        GenerateListOfDataPoints(
            function, lowerLimit, upperLimit, tolerance, list);
        return list;
    }

    /// <summary>
    /// Generates a list of data points.
    /// </summary>
    /// <param name="function">The function.</param>
    /// <param name="lowerLimit">The lower limit.</param>
    /// <param name="upperLimit">The upper limit.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <param name="list">A list of data points.</param>
    public static void GenerateListOfDataPoints(
        Func<double, double> function, double lowerLimit, double upperLimit, double tolerance, ListOfPoints list)
        => AdaptiveSimpsonIntegration.Integrate(
            function, lowerLimit, upperLimit, tolerance, list);

    /// <summary>
    /// Generates a list of data points.
    /// </summary>
    /// <param name="function">The function.</param>
    /// <param name="lowerLimit">The lower limit.</param>
    /// <param name="upperLimit">The upper limit.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>A list of data points.</returns>
    public static double Maximize(
        Func<double, double> function, double lowerLimit, double upperLimit, double tolerance)
    {
        ListOfPoints list = new();
        _ = AdaptiveSimpsonIntegration.Integrate(
            function, lowerLimit, upperLimit, tolerance, list);

        double maximumValue = double.MinValue;
        double maximumPosition = (lowerLimit + upperLimit) * 0.5;
        foreach (Point point in list)
        {
            if (point.FunctionValue > maximumValue)
            {
                maximumValue = point.FunctionValue;
                maximumPosition = point.Argument;
            }
        }

        double position = GoldenSectionSearch.Maximize(
            function, lowerLimit, maximumPosition, upperLimit);
        return position;
    }

    /// <summary>
    /// Evaluate the function at the specified value.
    /// </summary>
    /// <param name="x">The argument.</param>
    /// <returns>The result of the function.</returns>
    public double Evaluate(double x)
    {
        if (!_dictionary.TryGetValue(x, out double result))
        {
            result = function(x);
            _list?.Add(new Point(x, result));

            _dictionary.Add(x, result);
        }

        return result * _scaleFactor;
    }

    /// <summary>
    /// Evaluates the multidimensionalFunction at given arguments.
    /// </summary>
    /// <param name="arguments">Array of arguments.</param>
    /// <returns>Array with the multidimensionalFunction values.</returns>
    public double[] Evaluate(double[] arguments)
    {
        double[] values = new double[arguments.Length];

        for (int i = 0; i < arguments.Length; i++)
        {
            values[i] = Evaluate(arguments[i]);
            if ((values[i] < float.MinValue) ||
                (values[i] > float.MaxValue) ||
                double.IsNaN(values[i]))
            {
                throw new OverflowException();
            }
        }

        return values;
    }
}