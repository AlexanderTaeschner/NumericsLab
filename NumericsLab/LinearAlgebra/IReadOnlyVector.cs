// <copyright file="IReadOnlyVector.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>

using System.Numerics;

namespace NumericsLab.LinearAlgebra;

/// <summary>
/// Represents a read-only matrix with numeric elements.
/// </summary>
/// <typeparam name="T">The type of the numeric elements.</typeparam>
public interface IReadOnlyVector<T>
    where T : INumber<T>
{
    /// <summary>
    /// Gets the number of elements in the vector.
    /// </summary>
    int Dimensions { get; }

    /// <summary>
    /// Gets the value of the element at the specified index in the vector.
    /// </summary>
    /// <param name="index">The zero-based index of the element.</param>
    /// <returns>The value of the element at the specified index.</returns>
    T this[int index] { get; }
}