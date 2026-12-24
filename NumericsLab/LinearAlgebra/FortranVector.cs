// <copyright file="FortranVector.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

/// <summary>
/// Represents a one-based numeric vector with numeric elements.
/// </summary>
internal sealed class FortranVector<T> : NumericVector<T>
    where T : INumber<T>
{
    public FortranVector(int dimensions)
        : base(dimensions)
    {
    }

    public FortranVector(T[] vector)
        : base(vector)
    {
    }

    public FortranVector(Tensor<T> vector)
        : base(vector)
    {
    }

    public FortranVector(int dimensions, T initialValue)
        : base(dimensions, initialValue)
    {
    }

    /// <summary>
    /// Gets the value of the element at the specified index in the vector.
    /// </summary>
    /// <remarks>It is important that this indexes is marked as new,
    /// so that casting it to a NumericVector or below does not change the normal zero-based indexing behavior.</remarks>
    /// <param name="index">The one-based index of the element.</param>
    /// <returns>The value of the element at the specified one-based index.</returns>
    public new T this[int index]
    {
        get => _vector[index - 1];
        set => _vector[index - 1] = value;
    }

    /// <summary>
    /// Sets the value of the element at index i in the underlying array to v.
    /// </summary>
    /// <param name="i">The zero-based index of the element to set.</param>
    /// <param name="value">The value to set the element to.</param>
    internal void SetArrayElement(int i, T value) => _vector[i] = value;
}