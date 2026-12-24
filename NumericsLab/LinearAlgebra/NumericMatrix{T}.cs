//--------------------------------------------------------------------------
// <copyright file="NumericMatrix.cs" company="Alexander Täschner">
// Copyright (c) Alexander Täschner. All rights reserved.
// </copyright>
//--------------------------------------------------------------------------

using System.Numerics;
using System.Numerics.Tensors;

namespace NumericsLab.LinearAlgebra;

public class NumericMatrix<T> : ReadOnlyNumericMatrix<T>
    where T : INumber<T>
{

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

    public override T this[int row, int column]
    {
        get => _matrix[row, column];
        set => _matrix[row, column] = value;
    }
}