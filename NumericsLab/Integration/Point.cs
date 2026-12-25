// <copyright file="Point.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>------------------------------

using System.Diagnostics;

namespace NumericsLab.Integration;

/// <summary>
/// Class storing a data point.
/// </summary>
/// <param name="Argument"> Gets the argument value. </param>
/// <param name="FunctionValue"> Gets the function value. </param>
[DebuggerDisplay("{Argument}, {FunctionValue}")]
public record Point(double Argument, double FunctionValue) : IComparable<Point>
{
    /// <summary>
    /// Implements the operator &lt;.
    /// </summary>
    /// <param name="point1">The first point.</param>
    /// <param name="point2">The second point.</param>
    /// <returns>The result of the comparison.</returns>
    public static bool operator <(Point point1, Point point2)
        => point1 is not null && point1.CompareTo(point2) < 0;

    /// <summary>
    /// Implements the operator &gt;.
    /// </summary>
    /// <param name="point1">The first point.</param>
    /// <param name="point2">The second point.</param>
    /// <returns>The result of the comparison.</returns>
    public static bool operator >(Point point1, Point point2)
        => point1 is not null && point2 is not null && point1.CompareTo(point2) > 0;

    /// <summary>
    /// Implements the operator &lt;=.
    /// </summary>
    /// <param name="point1">The first point.</param>
    /// <param name="point2">The second point.</param>
    /// <returns>The result of the comparison.</returns>
    public static bool operator <=(Point point1, Point point2)
        => point1 is not null && point1.CompareTo(point2) <= 0;

    /// <summary>
    /// Implements the operator &gt;=.
    /// </summary>
    /// <param name="point1">The first point.</param>
    /// <param name="point2">The second point.</param>
    /// <returns>The result of the comparison.</returns>
    public static bool operator >=(Point point1, Point point2)
        => point1 is not null && point1.CompareTo(point2) >= 0;

    /// <summary>
    /// Compares the current object with another object of the same type.
    /// </summary>
    /// <param name="other">An object to compare with this object.</param>
    /// <returns>
    /// A 32-bit signed integer that indicates the relative order of
    /// the objects being compared.
    /// </returns>
    public int CompareTo(Point? other)
        => other is null ? 1 : FunctionValue.CompareTo(other.FunctionValue);
}