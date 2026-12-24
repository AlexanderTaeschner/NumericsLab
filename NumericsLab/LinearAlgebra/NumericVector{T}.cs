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
public class NumericVector<T> : ReadOnlyNumericVector<T>
    where T : INumber<T>
{
    /// <summary>
    /// Initializes a new instance of the <see cref="NumericVector{T}"/> class with the specified number of dimensions.
    /// </summary>
    /// <param name="dimensions">The number of dimensions.</param>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="dimensions"/> is less than or equal to zero.</exception>
    public NumericVector(int dimensions)
        : base(dimensions)
    {
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="NumericVector{T}"/> class from the specified array.
    /// </summary>
    /// <param name="vector">The array of values used to initialize the vector.</param>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="vector"/> is <see langword="null"/>.</exception>
    public NumericVector(T[] vector)
        : base(vector)
    {
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="NumericVector{T}"/> class
    /// with the specified number of dimensions and initial value.
    /// </summary>
    /// <param name="dimensions">The number of dimensions.</param>
    /// <param name="initialValue">The initial value assigned to each element.</param>
    public NumericVector(int dimensions, T initialValue)
        : base(dimensions, initialValue)
    {
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="NumericVector{T}"/> class.
    /// This constructor is internal, since we assume that the tensor corresponds to a vector, i.e. has only rank one.
    /// These assumptions are not checked in order to avoid unnecessary overhead.
    /// </summary>
    /// <param name="vector">The tensor that supplies the vector data.</param>
    /// <exception cref="ArgumentNullException">vector is null.</exception>
    internal NumericVector(Tensor<T> vector)
        : base(vector)
    {
    }

    internal NumericVector(ReadOnlyNumericVector<T> currentArguments)
        : base(currentArguments.Clone())
    {
    }

    /// <summary>
    /// Gets or sets the element at the specified index.
    /// </summary>
    /// <param name="index">The zero-based index of the element.</param>
    /// <returns>The element at the specified index.</returns>
    public new T this[int index]
    {
        get => _vector[index];
        set => _vector[index] = value;
    }

    /// <summary>
    /// Adds two numeric vectors.
    /// </summary>
    /// <param name="left">The first numeric vector.</param>
    /// <param name="right">The second numeric vector.</param>
    /// <returns>A numeric vector containing the element-wise sum.</returns>
    public static NumericVector<T> operator +(NumericVector<T> left, NumericVector<T> right)
        => new(left._vector + right._vector);

    /// <summary>
    /// Multiplies a numeric vector by a scalar.
    /// </summary>
    /// <param name="vector">The numeric vector.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>A numeric vector containing the multiplied values.</returns>
    public static NumericVector<T> operator *(NumericVector<T> vector, T scalar)
        => new(vector._vector * scalar);

    /// <summary>
    /// Multiplies a numeric vector by a scalar.
    /// </summary>
    /// <param name="vector">The numeric vector.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>A numeric vector containing the multiplied values.</returns>
    public static NumericVector<T> operator *(T scalar, NumericVector<T> vector)
        => new(scalar * vector._vector);

    /// <summary>
    /// Divides a numeric vector by a scalar.
    /// </summary>
    /// <param name="vector">The numeric vector.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>A numeric vector containing the divided values.</returns>
    public static NumericVector<T> operator /(NumericVector<T> vector, T scalar)
        => new(vector._vector / scalar);
}