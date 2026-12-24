//--------------------------------------------------------------------------
// <copyright file="NumericMatrix{T}.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

/// <summary>
/// Represents a mutable matrix of numeric values.
/// </summary>
/// <typeparam name="T">The numeric type used by matrix elements.</typeparam>
public class NumericMatrix<T> : ReadOnlyNumericMatrix<T>
    where T : INumber<T>
{
    /// <summary>
    /// Initializes a new instance of the <see cref="NumericMatrix{T}"/> class
    /// with the specified number of rows and columns.
    /// </summary>
    /// <param name="rows">The number of rows.</param>
    /// <param name="columns">The number of columns.</param>
    public NumericMatrix(int rows, int columns)
        : base(rows, columns)
    {
    }

    internal NumericMatrix(ReadOnlyNumericMatrix<T> matrixA)
        : base(matrixA.Clone())
    {
    }

    private protected NumericMatrix(Tensor<T> matrix)
        : base(matrix)
    {
    }

    /// <summary>
    /// Gets or sets the element at the specified row and column.
    /// </summary>
    /// <param name="row">The zero-based row index.</param>
    /// <param name="column">The zero-based column index.</param>
    /// <returns>The element at the specified position.</returns>
    public new T this[int row, int column]
    {
        get => _matrix[row, column];
        set => _matrix[row, column] = value;
    }

    internal new NumericMatrix<T> Clone()
    {
        Tensor<T> copy = Tensor.CreateFromShapeUninitialized<T>(_matrix.Lengths);
        _matrix.CopyTo(copy);
        return new(copy);
    }
}