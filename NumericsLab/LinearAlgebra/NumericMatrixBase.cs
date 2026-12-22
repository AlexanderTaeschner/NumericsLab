//--------------------------------------------------------------------------
// <copyright file="NumericMatrixBase.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

public abstract class NumericMatrixBase<T> : IReadOnlyMatrix<T>
    where T : INumber<T>
{
    private protected readonly Tensor<T> _matrix;

    private protected NumericMatrixBase(int rows, int columns)
    {
        if (rows <= 0)
        {
            throw new ArgumentOutOfRangeException(nameof(rows), "Number of rows must be greater than zero.");
        }

        if (columns <= 0)
        {
            throw new ArgumentOutOfRangeException(nameof(columns), "Number of columns must be greater than zero.");
        }

        _matrix = Tensor.CreateFromShape<T>([rows, columns]);
    }

    private protected NumericMatrixBase(Tensor<T> matrix)
        => _matrix = matrix ?? throw new ArgumentNullException(nameof(matrix), "Matrix cannot be null.");

    public virtual T this[int row, int column]
    {
        get => _matrix[row, column];
        set => throw new InvalidOperationException("Matrix is read-only.");
    }

    public int NumberOfColumns => (int)_matrix.Lengths[1];

    public int NumberOfRows => (int)_matrix.Lengths[0];

    public ReadOnlyNumericVector<T> GetColumn(int columnIndex)
    {
        Tensor<T> columnTensor = _matrix.Slice(.., columnIndex..(columnIndex + 1));
        columnTensor = columnTensor.Reshape([NumberOfRows]);
        return new ReadOnlyNumericVector<T>(columnTensor);
    }
}