//--------------------------------------------------------------------------
// <copyright file="NumericMatrixBase.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

/// <summary>
/// Provides a base implementation for numeric matrices.
/// </summary>
/// <remarks>Derives from <see cref="IReadOnlyMatrix{T}"/> and stores matrix elements in a tensor.</remarks>
/// <typeparam name="T">The numeric element type.</typeparam>
public abstract class NumericMatrixBase<T> : IReadOnlyMatrix<T>
    where T : INumber<T>
{
#pragma warning disable SA1401 // Fields should be private, but in this case the derived classes need access to the matrix tensor.
    private protected readonly Tensor<T> _matrix;
#pragma warning restore SA1401 // Fields should be private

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

    /// <summary>
    /// Gets the number of columns in the matrix.
    /// </summary>
    public int NumberOfColumns => (int)_matrix.Lengths[1];

    /// <summary>
    /// Gets the number of rows in the matrix.
    /// </summary>
    public int NumberOfRows => (int)_matrix.Lengths[0];

    /// <summary>
    /// Gets the element at the specified row and column.
    /// </summary>
    /// <param name="row">The zero-based row index.</param>
    /// <param name="column">The zero-based column index.</param>
    /// <returns>The element at the specified position.</returns>
    public T this[int row, int column] => _matrix[row, column];

    /// <summary>
    /// Gets the specified column from the matrix.
    /// </summary>
    /// <param name="columnIndex">The zero-based index of the column.</param>
    /// <returns>A read-only numeric vector containing the column values.</returns>
    public ReadOnlyNumericVector<T> GetColumn(int columnIndex)
    {
        Tensor<T> columnTensor = _matrix.Slice(.., columnIndex..(columnIndex + 1));
        columnTensor = columnTensor.Reshape([NumberOfRows]);
        return new ReadOnlyNumericVector<T>(columnTensor);
    }
}