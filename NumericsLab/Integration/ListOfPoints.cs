//--------------------------------------------------------------------------------------
// <copyright file="ListOfPoints.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------------------

namespace NumericsLab.Integration;

/// <summary>
/// Class used to store a list of data points.
/// </summary>
public sealed class ListOfPoints
{
    /// <summary>
    /// Internal list used to store the data.
    /// </summary>
    private readonly List<Point> _list = [with(100)];

    /// <summary>
    /// Adds the specified point.
    /// </summary>
    /// <param name="point">The point.</param>
    public void Add(Point point) => _list.Add(point);

    /// <summary>
    /// Sorts the list using the specified comparison.
    /// </summary>
    /// <param name="comparison">The comparison.</param>
    public void Sort(Comparison<Point> comparison) => _list.Sort(comparison);

    /// <summary>
    /// Returns an enumerator that iterates through the list.
    /// </summary>
    /// <returns>An enumerator for the list.</returns>
    public IEnumerator<Point> GetEnumerator() => _list.GetEnumerator();
}