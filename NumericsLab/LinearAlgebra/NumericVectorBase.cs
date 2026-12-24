// <copyright file="NumericVectorBase.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

/// <summary>
/// Represents a base class for numeric vectors.
/// </summary>
/// <typeparam name="T">The numeric element type.</typeparam>
public abstract class NumericVectorBase<T> : IReadOnlyVector<T>
    where T : INumber<T>
{
#pragma warning disable SA1401 // Fields should be private, but in this case it has to be internal, so that the Matrix types can access it.
    internal Tensor<T> _vector;
#pragma warning restore SA1401 // Fields should be private

    private protected NumericVectorBase(int dimensions)
    {
        if (dimensions <= 0)
        {
            throw new ArgumentOutOfRangeException(nameof(dimensions), "Dimensions must be greater than zero.");
        }

        _vector = new T[dimensions];
    }

    private protected NumericVectorBase(int dimensions, T initialValue)
        : this(dimensions) => _vector.Fill(initialValue);

    private protected NumericVectorBase(T[] vector)
        => _vector = vector ?? throw new ArgumentNullException(nameof(vector), "Vector cannot be null.");

    private protected NumericVectorBase(Tensor<T> vector)
        => _vector = vector ?? throw new ArgumentNullException(nameof(vector), "Vector cannot be null.");

    /// <summary>
    /// Gets the number of dimensions.
    /// </summary>
    public int Dimensions => (int)_vector.Lengths[0];

    /// <summary>
    /// Gets the element at the specified index.
    /// </summary>
    /// <param name="index">The zero-based index of the element.</param>
    /// <returns>The element at the specified index.</returns>
    public T this[int index] => _vector[index];

    /// <summary>
    /// Returns the Euclidean norm of the vector.
    /// </summary>
    /// <param name="numericVector">The numeric vector.</param>
    /// <returns>The Euclidean norm of the vector.</returns>
    /// <typeparam name="T1">The numeric element type.</typeparam>
    public static T1 Norm<T1>(NumericVectorBase<T1> numericVector)
        where T1 : INumber<T1>, IRootFunctions<T1>
        => Tensor.Norm(numericVector._vector.AsReadOnlyTensorSpan());

    /// <summary>
    /// Computes the dot product of this numeric vector with another numeric vector.
    /// </summary>
    /// <param name="b">The numeric vector to compute the dot product with.</param>
    /// <returns>The dot product of the two numeric vectors.</returns>
    public T DotProduct(NumericVector<T> b) => Tensor.Dot<T>(_vector, b._vector);

    /// <summary>
    /// Creates an array containing the elements of the vector.
    /// </summary>
    /// <returns>An array containing the elements of the vector.</returns>
    public T[] ToArray() => [.. _vector];
}