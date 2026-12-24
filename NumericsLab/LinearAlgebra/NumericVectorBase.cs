// <copyright file="NumericVector{T}.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

public abstract class NumericVectorBase<T> : IReadOnlyVector<T>
    where T : INumber<T>
{
    internal Tensor<T> _vector;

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
    /// Returns the Euclidean norm of the vector.
    /// </summary>
    /// <returns>The Euclidean norm of the vector.</returns>
    public static T Norm<T>(NumericVectorBase<T> numericVector) where T : INumber<T>, IRootFunctions<T> => Tensor.Norm<T>(numericVector._vector.AsReadOnlyTensorSpan());

    /// <summary>
    /// Gets the element at the specified index.
    /// </summary>
    /// <param name="index">The zero-based index of the element.</param>
    /// <returns>The element at the specified index.</returns>
    public virtual T this[int index]
    {
        get => _vector[index];
        set => throw new NotSupportedException("Setting elements is not supported.");
    }

    /// <summary>
    /// Gets the number of dimensions.
    /// </summary>
    public int Dimensions => (int)_vector.Lengths[0];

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