// <copyright file="DataRangeCache.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using NumericsLab.Integration;

namespace NumericsLab.RootFinding;

/// <summary>
/// Used to cache result of a monotone function.
/// </summary>
public class DataRangeCache
{
    /// <summary>
    /// Dictionary used to store calculated values.
    /// </summary>
    private readonly List<Point> _dictionary =
        [with(100)];

    /// <summary>
    /// Minimum allowed argument value.
    /// </summary>
    private readonly double _minimumArgument = double.NaN;

    /// <summary>
    /// Maximum allowed argument value.
    /// </summary>
    private readonly double _maximumArgument = double.NaN;

    /// <summary>
    /// Minimum distance of stored argument values.
    /// </summary>
    private readonly double _deltaArgument = double.NaN;

    /// <summary>
    /// Minimum distance of stored function values.
    /// </summary>
    private readonly double _deltaFunctionValue = double.NaN;

    /// <summary>
    /// Initializes a new instance of the <see cref="DataRangeCache"/> class.
    /// </summary>
    /// <param name="minimumArgument">The minimum allowed argument value.</param>
    /// <param name="minimumFunctionValue">The function value at the minimum allowed argument value.</param>
    /// <param name="maximumArgument">The maximum allowed argument value.</param>
    /// <param name="maximumFunctionValue">The function value at the maximum allowed argument value.</param>
    /// <param name="deltaArgument">The minimum distance of stored argument values.</param>
    /// <param name="deltaFunctionValue">The minimum distance of stored function values.</param>
    public DataRangeCache(
        double minimumArgument,
        double minimumFunctionValue,
        double maximumArgument,
        double maximumFunctionValue,
        double deltaArgument,
        double deltaFunctionValue)
    {
        Add(minimumArgument, minimumFunctionValue);
        Add(maximumArgument, maximumFunctionValue);

        _deltaArgument = deltaArgument;
        _deltaFunctionValue = deltaFunctionValue;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DataRangeCache"/> class.
    /// </summary>
    /// <param name="minimumArgument">The minimum allowed argument value.</param>
    /// <param name="maximumArgument">The maximum allowed argument value.</param>
    /// <param name="deltaArgument">The minimum distance of stored argument values.</param>
    /// <param name="deltaFunctionValue">The minimum distance of stored function values.</param>
    public DataRangeCache(
        double minimumArgument,
        double maximumArgument,
        double deltaArgument,
        double deltaFunctionValue)
    {
        _minimumArgument = minimumArgument;
        _maximumArgument = maximumArgument;
        _deltaArgument = deltaArgument;
        _deltaFunctionValue = deltaFunctionValue;
    }

    /// <summary>
    /// Adds the specified data point.
    /// </summary>
    /// <param name="argument">The argument value of the new data point.</param>
    /// <param name="functionValue">The function value of the new data point.</param>
    public void Add(double argument, double functionValue)
    {
        Point p = new(argument, functionValue);
        int index = _dictionary.BinarySearch(p);
        if (index < 0)
        {
            index = ~index;

            if (_dictionary.Count > 2)
            {
                if ((index != 0) && (index != _dictionary.Count))
                {
                    if ((Math.Abs(argument - _dictionary[index - 1].Argument) <= _deltaArgument) ||
                    (Math.Abs(argument - _dictionary[index].Argument) <= _deltaArgument))
                    {
                        return;
                    }

                    if ((Math.Abs(functionValue - _dictionary[index - 1].FunctionValue) <= _deltaFunctionValue) ||
                    (Math.Abs(functionValue - _dictionary[index].FunctionValue) <= _deltaFunctionValue))
                    {
                        return;
                    }

                    if ((argument <= _dictionary[index - 1].Argument) ||
                        (argument >= _dictionary[index].Argument))
                    {
                        throw new ArgumentOutOfRangeException(nameof(functionValue));
                    }
                }
            }

            _dictionary.Insert(index, p);
        }
        else
        {
            return;
        }
    }

    /// <summary>
    /// Gets the argument range containg the argument which corresponds to
    /// the specified function value or the argument value if it is already
    /// cached.
    /// </summary>
    /// <param name="functionValue">The function value.</param>
    /// <returns>The argument range or the correct argument value.</returns>
    public double[] GetRange(double functionValue)
    {
        if (_dictionary.Count > 2)
        {
            Point p;
            int index = _dictionary.BinarySearch(new Point(0.0, functionValue));
            if (index < 0)
            {
                index = ~index;
                if (index == 0)
                {
                    p = _dictionary[0];
                    if (Math.Abs(functionValue - p.FunctionValue) <= 1.0e-13)
                    {
                        return [p.Argument];
                    }

                    Point point1 = _dictionary[1];
                    return
                        point1.Argument < p.Argument
                            ? [p.Argument, _maximumArgument]
                            : [_minimumArgument, p.Argument];
                }

                if (index == _dictionary.Count)
                {
                    p = _dictionary[^1];
                    return
                        Math.Abs(functionValue - p.FunctionValue) <= 1.0e-13
                            ? [p.Argument]
                            : _dictionary[^2].Argument < p.Argument
                                ? [p.Argument, _maximumArgument]
                                : [_minimumArgument, p.Argument];
                }

                double[]? range =
                [
                    _dictionary[index - 1].Argument,
                    _dictionary[index].Argument,
                ];

                return range;
            }

            p = _dictionary[index];
            return [p.Argument];
        }

        // dictionary.Count == 0
        return [_minimumArgument, _maximumArgument];
    }
}