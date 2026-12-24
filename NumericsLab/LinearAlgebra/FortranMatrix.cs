// <copyright file="FortranMatrix.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

internal sealed class FortranMatrix<T> : NumericMatrix<T>
    where T : INumber<T>
{
    public FortranMatrix(ReadOnlyNumericMatrix<T> matrixA)
        : base(matrixA)
    {
    }

    public FortranMatrix(int numberOfRows, int numberOfColumns)
        : base(numberOfRows, numberOfColumns)
    {
    }

    /// <summary>
    /// Gets or sets the value of the element at the specified one-based row and column indices in the matrix.
    /// </summary>
    /// <param name="oneBasedRowIndex">The one-based row index of the element.</param>
    /// <param name="oneBasedColumnIndex">The one-based column index of the element.</param>
    /// <returns>The value of the element at the specified one-based row and column indices.</returns>
    public new T this[int oneBasedRowIndex, int oneBasedColumnIndex]
    {
        get => _matrix[oneBasedRowIndex - 1, oneBasedColumnIndex - 1];
        set => _matrix[oneBasedRowIndex - 1, oneBasedColumnIndex - 1] = value;
    }

    internal FortranVector<T> GetColumnVector(int oneBasedColumnIndex, int oneBasedStartRowIndex = 1)
    {
        Tensor<T> columnVector = _matrix.Slice((oneBasedStartRowIndex - 1).., (oneBasedColumnIndex - 1)..oneBasedColumnIndex);
        columnVector = columnVector.Reshape([columnVector.Lengths[0]]);
        return new FortranVector<T>(columnVector);
    }
}