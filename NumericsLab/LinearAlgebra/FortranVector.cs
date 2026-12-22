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

    /// <inheritdoc/>
    public override T this[int index]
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