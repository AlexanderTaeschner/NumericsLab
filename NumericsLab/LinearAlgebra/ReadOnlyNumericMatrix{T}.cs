//--------------------------------------------------------------------------
// <copyright file="ReadOnlyNumericMatrix{T}.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

/// <summary>
/// Represents a read-only numeric matrix.
/// </summary>
/// <typeparam name="T">The numeric element type.</typeparam>
public class ReadOnlyNumericMatrix<T> : NumericMatrixBase<T>
    where T : INumber<T>
{
    internal ReadOnlyNumericMatrix(ReadOnlyNumericMatrix<T> matrixA)
        : this(matrixA._matrix)
    {
    }

    private protected ReadOnlyNumericMatrix(int rows, int columns)
        : base(rows, columns)
    {
    }

    private protected ReadOnlyNumericMatrix(Tensor<T> matrix)
        : base(matrix)
    {
    }

    /// <summary>
    /// Multiplies a read-only numeric matrix by a scalar.
    /// </summary>
    /// <param name="matrix">The matrix to multiply.</param>
    /// <param name="scalar">The scalar to multiply by.</param>
    /// <returns>A read-only numeric matrix containing the scaled values.</returns>
    /// <exception cref="ArgumentNullException">matrix is null.</exception>
    public static ReadOnlyNumericMatrix<T> operator *(ReadOnlyNumericMatrix<T> matrix, T scalar)
    {
        if (matrix is null)
        {
            throw new ArgumentNullException(nameof(matrix), "Matrix cannot be null.");
        }

        Tensor<T> resultTensor = matrix._matrix * scalar;
        return new ReadOnlyNumericMatrix<T>(resultTensor);
    }

    /// <summary>
    /// Multiplies a scalar by a read-only numeric matrix.
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <param name="matrix">The matrix to multiply.</param>
    /// <returns>A read-only numeric matrix containing the scalar-matrix product.</returns>
    public static ReadOnlyNumericMatrix<T> operator *(T scalar, ReadOnlyNumericMatrix<T> matrix)
        => matrix * scalar;

    /// <summary>
    /// Multiplies this matrix by a vector.
    /// </summary>
    /// <param name="a">The vector to multiply with the matrix.</param>
    /// <returns>A read-only numeric vector containing the resulting column vector.</returns>
    /// <exception cref="ArgumentException">The matrix column count does not match the vector dimension.</exception>
    public ReadOnlyNumericVector<T> MultiplyWith(ReadOnlyNumericVector<T> a)
    {
        if (NumberOfColumns != a.Dimensions)
        {
            throw new ArgumentException("Matrix and vector dimensions do not match for multiplication.");
        }

        Tensor<T> resultVector = new T[NumberOfRows];
        for (int i = 0; i < NumberOfRows; i++)
        {
            Tensor<T> row = _matrix.Slice(i..(i + 1), ..);
            resultVector[i] = Tensor.Dot<T>(row, a._vector);
        }

        return new ReadOnlyNumericVector<T>(resultVector);
    }

    internal ReadOnlyNumericMatrix<T> Clone()
    {
        Tensor<T> copy = Tensor.CreateFromShapeUninitialized<T>(_matrix.Lengths);
        _matrix.CopyTo(copy);
        return new(copy);
    }
}