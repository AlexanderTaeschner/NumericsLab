// <copyright file="NumericVector{T}.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

/// <summary>
/// Represents a fixed-size numeric vector.
/// </summary>
/// <typeparam name="T">The type of the vector elements.</typeparam>
public class ReadOnlyNumericVector<T> : NumericVectorBase<T>
    where T : INumber<T>
{
    internal ReadOnlyNumericVector(int dimensions)
        : base(dimensions)
    {
    }

    internal ReadOnlyNumericVector(int dimensions, T initialValue)
        : base(dimensions, initialValue)
    {
    }

    internal ReadOnlyNumericVector(Tensor<T> vector)
        : base(vector)
    {
    }

    internal ReadOnlyNumericVector(ReadOnlyNumericVector<T> readOnlyVector)
        : base(readOnlyVector._vector)
    {
    }

    internal ReadOnlyNumericVector(ReadOnlyNumericVector<T> vector, Range range)
        : base(vector._vector[range])
    {
    }

    private protected ReadOnlyNumericVector(T[] vector)
        : base(vector)
    {
    }

    /// <summary>
    /// Creates a read-only numeric vector from an array.
    /// </summary>
    /// <param name="vector">The array of elements used to create the vector.</param>
    public static implicit operator ReadOnlyNumericVector<T>(T[] vector) => new(vector);

    /// <summary>
    /// Adds two numeric vectors.
    /// </summary>
    /// <param name="left">The first numeric vector.</param>
    /// <param name="right">The second numeric vector.</param>
    /// <returns>A numeric vector containing the element-wise sum.</returns>
    public static ReadOnlyNumericVector<T> operator +(ReadOnlyNumericVector<T> left, ReadOnlyNumericVector<T> right)
    {
        return new(left._vector + right._vector);
    }

    /// <summary>
    /// Subtracts two numeric vectors.
    /// </summary>
    /// <param name="left">The first numeric vector.</param>
    /// <param name="right">The second numeric vector.</param>
    /// <returns>A numeric vector containing the element-wise difference.</returns>
    public static ReadOnlyNumericVector<T> operator -(ReadOnlyNumericVector<T> left, ReadOnlyNumericVector<T> right)
    {
        return new(left._vector - right._vector);
    }

    /// <summary>
    /// Multiplies a numeric vector by a scalar.
    /// </summary>
    /// <param name="vector">The numeric vector.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>A numeric vector containing the multiplied values.</returns>
    public static ReadOnlyNumericVector<T> operator *(ReadOnlyNumericVector<T> vector, T scalar)
    {
        return new(vector._vector * scalar);
    }

    /// <summary>
    /// Multiplies a numeric vector by a scalar.
    /// </summary>
    /// <param name="vector">The numeric vector.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>A numeric vector containing the multiplied values.</returns>
    public static ReadOnlyNumericVector<T> operator *(T scalar, ReadOnlyNumericVector<T> vector)
    {
        return new(scalar * vector._vector);
    }

    /// <summary>
    /// Divides a numeric vector by a scalar.
    /// </summary>
    /// <param name="vector">The numeric vector.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>A numeric vector containing the divided values.</returns>
    public static ReadOnlyNumericVector<T> operator /(ReadOnlyNumericVector<T> vector, T scalar)
    {
        return new(vector._vector / scalar);
    }

    internal ReadOnlyNumericVector<T> Clone()
    {
        Tensor<T> copy = Tensor.CreateFromShapeUninitialized<T>(_vector.Lengths);
        _vector.CopyTo(copy);
        return new(copy);
    }
}