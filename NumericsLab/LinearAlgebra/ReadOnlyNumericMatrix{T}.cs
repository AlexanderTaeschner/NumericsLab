//--------------------------------------------------------------------------
// <copyright file="NumericMatrix.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

public class ReadOnlyNumericMatrix<T> : NumericMatrixBase<T>
    where T : INumber<T>
{

    private protected ReadOnlyNumericMatrix(int rows, int columns)
        : base(rows, columns)
    {
    }

    private protected ReadOnlyNumericMatrix(Tensor<T> matrix)
        : base(matrix)
    {
    }

    private protected ReadOnlyNumericMatrix(ReadOnlyNumericMatrix<T> matrixA)
        : this(matrixA._matrix)
    {
    }

    public static ReadOnlyNumericMatrix<T> operator *(ReadOnlyNumericMatrix<T> matrix, T scalar)
    {
        if (matrix is null)
        {
            throw new ArgumentNullException(nameof(matrix), "Matrix cannot be null.");
        }

        Tensor<T> resultTensor = matrix._matrix * scalar;
        return new ReadOnlyNumericMatrix<T>(resultTensor);
    }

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