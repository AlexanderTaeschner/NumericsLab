using NumericsLab.LinearAlgebra;
using Xunit;

namespace NumericsLab.Tests;

public class TestSingularValueDecomposition
{
    [Fact]
    public void TestMethod1()
    {
        // example taken from https://www.geeksforgeeks.org/data-science/singular-value-decomposition-svd/
        NumericMatrix<double> matrixA = new(2, 3);
        matrixA[0, 0] = 3.0;
        matrixA[0, 1] = 2.0;
        matrixA[0, 2] = 2.0;
        matrixA[1, 0] = 2.0;
        matrixA[1, 1] = 3.0;
        matrixA[1, 2] = -2.0;

        SingularValueDecomposition singularValueDecomposition =
            new SingularValueDecomposition(matrixA);
        ReadOnlyNumericVector<double> singularValues = singularValueDecomposition.SingularValues;
        ReadOnlyNumericMatrix<double> uMatrix = singularValueDecomposition.MatrixU;
        ReadOnlyNumericMatrix<double> vMatrix = singularValueDecomposition.MatrixV;
        Assert.Equal(2, singularValues.Dimensions);
        Assert.Equal(5.0, singularValues[0], 1.0e-14);
        Assert.Equal(3.0, singularValues[1]);

        Assert.Equal(2, uMatrix.NumberOfRows);
        Assert.Equal(2, uMatrix.NumberOfColumns);
        Assert.Equal(-1.0 / Math.Sqrt(2.0), uMatrix[0, 0], 1.0e-14);
        Assert.Equal(-1.0 / Math.Sqrt(2.0), uMatrix[1, 0], 1.0e-14);

        Assert.Equal(-1.0 / Math.Sqrt(2.0), uMatrix[0, 1], 1.0e-14);
        Assert.Equal(1.0 / Math.Sqrt(2.0), uMatrix[1, 1]);

        Assert.Equal(3, vMatrix.NumberOfRows);
        Assert.Equal(3, vMatrix.NumberOfColumns);
        Assert.Equal(-1.0 / Math.Sqrt(2.0), vMatrix[0, 0], 1.0e-14);
        Assert.Equal(-1.0 / Math.Sqrt(2.0), vMatrix[1, 0], 1.0e-14);
        Assert.Equal(0.0, vMatrix[2, 0], 1.0e-16);

        Assert.Equal(-1.0 / Math.Sqrt(18.0), vMatrix[0, 1], 1.0e-14);
        Assert.Equal(1.0 / Math.Sqrt(18.0), vMatrix[1, 1], 1.0e-14);
        Assert.Equal(-4.0 / Math.Sqrt(18.0), vMatrix[2, 1], 1.0e-14);

        Assert.Equal(-2.0 / 3.0, vMatrix[0, 2], 1.0e-14);
        Assert.Equal(2.0 / 3.0, vMatrix[1, 2], 1.0e-14);
        Assert.Equal(1.0 / 3.0, vMatrix[2, 2], 1.0e-14);
    }


    [Fact]
    public void TestMethod2()
    {
        // taken from https://netlib.org/linpack/chk/dsv.f test case "BIDIAGONAL MATRIX WITH ZERO AT END."
        NumericMatrix<double> matrixA = new(4, 4);

        matrixA[0, 0] = 1.0;
        matrixA[0, 1] = 1.0;

        matrixA[1, 1] = 2.0;
        matrixA[1, 2] = 1.0;

        matrixA[2, 2] = 3.0;
        matrixA[2, 3] = 1.0;

        SingularValueDecomposition singularValueDecomposition =
            new SingularValueDecomposition(matrixA);
        ReadOnlyNumericVector<double> singularValues = singularValueDecomposition.SingularValues;
        ReadOnlyNumericMatrix<double> uMatrix = singularValueDecomposition.MatrixU;
        ReadOnlyNumericMatrix<double> vMatrix = singularValueDecomposition.MatrixV;
        Assert.Equal(4, singularValues.Dimensions);
        Assert.Equal(3.38887565114843, singularValues[0], 1.0e-14);
        Assert.Equal(2.17824526053495, singularValues[1], 1.0e-15);
        Assert.Equal(0.877934739038359, singularValues[2], 1.0e-15);
        Assert.Equal(0.0, singularValues[3]);

        Assert.Equal(4, uMatrix.NumberOfRows);
        Assert.Equal(4, uMatrix.NumberOfColumns);
        Assert.Equal(-0.09311489386172608, uMatrix[0, 0]);
        Assert.Equal(-0.441573089483238, uMatrix[1, 0], 1.0e-15);
        Assert.Equal(-0.892380425146892, uMatrix[2, 0], 1.0e-15);
        Assert.Equal(0.0, uMatrix[3, 0]);

        Assert.Equal(-0.534737797064419, uMatrix[0, 1], 1.0e-15);
        Assert.Equal(-0.733861429953662, uMatrix[1, 1], 1.0e-15);
        Assert.Equal(0.418930650605872, uMatrix[2, 1], 1.0e-15);
        Assert.Equal(0.0, uMatrix[3, 1]);

        Assert.Equal(-0.839872076528212, uMatrix[0, 2], 1e-15);
        Assert.Equal(0.516198225753048, uMatrix[1, 2], 1e-15);
        Assert.Equal(-0.167792391953847, uMatrix[2, 2], 1e-15);
        Assert.Equal(0.0, uMatrix[3, 2]);

        Assert.Equal(0.0, uMatrix[0, 3]);
        Assert.Equal(0.0, uMatrix[1, 3]);
        Assert.Equal(0.0, uMatrix[2, 3]);
        Assert.Equal(1.0, uMatrix[3, 3]);

        Assert.Equal(4, vMatrix.NumberOfRows);
        Assert.Equal(4, vMatrix.NumberOfColumns);
        Assert.Equal(-0.02747663338729208, vMatrix[0, 0], 1e-15);
        Assert.Equal(-0.288078163179982, vMatrix[1, 0], 1e-15);
        Assert.Equal(-0.920279964792169, vMatrix[2, 0], 1e-15);
        Assert.Equal(-0.263326399965275, vMatrix[3, 0], 1e-15);


        Assert.Equal(-0.245490168968894, vMatrix[0, 1], 1e-15);
        Assert.Equal(-0.919299903115576, vMatrix[1, 1], 1e-15);
        Assert.Equal(0.240069624545185, vMatrix[2, 1], 1e-15);
        Assert.Equal(0.192324830539509, vMatrix[3, 1], 1e-15);

        Assert.Equal(-0.956645225644178, vMatrix[0, 2], 1e-15);
        Assert.Equal(0.219292353311777, vMatrix[1, 2], 1e-15);
        Assert.Equal(0.01460364799501114, vMatrix[2, 2], 1e-15);
        Assert.Equal(-0.191121713827656, vMatrix[3, 2], 1e-15);

        Assert.Equal(-0.154303349962092, vMatrix[0, 3], 1e-15);
        Assert.Equal(0.154303349962092, vMatrix[1, 3], 1e-15);
        Assert.Equal(-0.308606699924184, vMatrix[2, 3], 1e-15);
        Assert.Equal(0.925820099772552, vMatrix[3, 3], 1e-15);
    }


    [Fact]
    public void TestMethod3()
    {
        // example taken from https://en.wikipedia.org/wiki/Singular_value_decomposition#Example
        NumericMatrix<double> matrixA = new(4, 5);
        matrixA[0, 0] = 4.0;
        matrixA[0, 1] = 8.0;
        matrixA[0, 2] = 8.0;
        matrixA[0, 3] = 0.0;
        matrixA[0, 4] = 0.0;

        matrixA[1, 0] = -3.0;
        matrixA[1, 1] = -6.0;
        matrixA[1, 2] = -6.0;
        matrixA[1, 3] = 0.0;
        matrixA[1, 4] = 0.0;

        matrixA[2, 0] = -4.0;
        matrixA[2, 1] = 4.0;
        matrixA[2, 2] = -2.0;
        matrixA[2, 3] = 0.0;
        matrixA[2, 4] = 0.0;

        matrixA[3, 0] = 0.0;
        matrixA[3, 1] = 0.0;
        matrixA[3, 2] = 0.0;
        matrixA[3, 3] = -4.0;
        matrixA[3, 4] = 3.0;


        SingularValueDecomposition singularValueDecomposition =
            new SingularValueDecomposition(matrixA);
        ReadOnlyNumericVector<double> singularValues = singularValueDecomposition.SingularValues;
        ReadOnlyNumericMatrix<double> uMatrix = singularValueDecomposition.MatrixU;
        ReadOnlyNumericMatrix<double> vMatrix = singularValueDecomposition.MatrixV;
        Assert.Equal(4, singularValues.Dimensions);
        Assert.Equal(15.0, singularValues[0], 1.0e-14);
        Assert.Equal(6.0, singularValues[1], 1.0e-14);
        Assert.Equal(5.0, singularValues[2], 1.0e-14);
        Assert.Equal(0.0, singularValues[3], 1.0e-14);

        Assert.Equal(4, uMatrix.NumberOfRows);
        Assert.Equal(4, uMatrix.NumberOfColumns);

        Assert.Equal(-4.0 / 5.0, uMatrix[0, 0], 1.0e-15);
        Assert.Equal(3.0 / 5.0, uMatrix[1, 0], 1.0e-15);
        Assert.Equal(0.0, uMatrix[2, 0], 1.0e-15);
        Assert.Equal(0.0, uMatrix[3, 0]);

        ReadOnlyNumericVector<double> columnU = singularValueDecomposition.GetMatrixUColumn(0);
        Assert.Equal(4, columnU.Dimensions);
        Assert.Equal(-4.0 / 5.0, columnU[0], 1.0e-15);
        Assert.Equal(3.0 / 5.0, columnU[1], 1.0e-15);
        Assert.Equal(0.0, columnU[2], 1.0e-15);
        Assert.Equal(0.0, columnU[3]);

        Assert.Equal(0.0, uMatrix[0, 1], 1.0e-15);
        Assert.Equal(0.0, uMatrix[1, 1], 1.0e-16);
        Assert.Equal(1.0, uMatrix[2, 1], 1.0e-14);
        Assert.Equal(0.0, uMatrix[3, 1]);

        columnU = singularValueDecomposition.GetMatrixUColumn(1);
        Assert.Equal(4, columnU.Dimensions);
        Assert.Equal(0.0, columnU[0], 1.0e-15);
        Assert.Equal(0.0, columnU[1], 1.0e-16);
        Assert.Equal(1.0, columnU[2], 1.0e-14);
        Assert.Equal(0.0, columnU[3]);

        Assert.Equal(0.0, uMatrix[0, 2]);
        Assert.Equal(0.0, uMatrix[1, 2]);
        Assert.Equal(0.0, uMatrix[2, 2]);
        Assert.Equal(1.0, uMatrix[3, 2]);

        columnU = singularValueDecomposition.GetMatrixUColumn(2);
        Assert.Equal(4, columnU.Dimensions);
        Assert.Equal(0.0, columnU[0]);
        Assert.Equal(0.0, columnU[1]);
        Assert.Equal(0.0, columnU[2]);
        Assert.Equal(1.0, columnU[3]);

        Assert.Equal(-3.0 / 5.0, uMatrix[0, 3], 1.0e-15);
        Assert.Equal(-4.0 / 5.0, uMatrix[1, 3], 1.0e-15);
        Assert.Equal(0.0, uMatrix[2, 3], 1.0e-16);
        Assert.Equal(0.0, uMatrix[3, 3]);

        columnU = singularValueDecomposition.GetMatrixUColumn(3);
        Assert.Equal(4, columnU.Dimensions);
        Assert.Equal(-3.0 / 5.0, columnU[0], 1.0e-15);
        Assert.Equal(-4.0 / 5.0, columnU[1], 1.0e-15);
        Assert.Equal(0.0, columnU[2], 1.0e-16);
        Assert.Equal(0.0, columnU[3]);

        Assert.Equal(5, vMatrix.NumberOfRows);
        Assert.Equal(5, vMatrix.NumberOfColumns);

        Assert.Equal(-1.0 / 3.0, vMatrix[0, 0], 1.0e-15);
        Assert.Equal(-2.0 / 3.0, vMatrix[1, 0], 1.0e-15);
        Assert.Equal(-2.0 / 3.0, vMatrix[2, 0], 1.0e-15);
        Assert.Equal(0.0, vMatrix[3, 0]);
        Assert.Equal(0.0, vMatrix[4, 0]);

        ReadOnlyNumericVector<double> columnV = singularValueDecomposition.GetMatrixVColumn(0);
        Assert.Equal(5, columnV.Dimensions);
        Assert.Equal(-1.0 / 3.0, columnV[0], 1.0e-15);
        Assert.Equal(-2.0 / 3.0, columnV[1], 1.0e-15);
        Assert.Equal(-2.0 / 3.0, columnV[2], 1.0e-15);
        Assert.Equal(0.0, columnV[3]);
        Assert.Equal(0.0, columnV[4]);

        Assert.Equal(-2.0/3.0, vMatrix[0, 1], 1.0e-15);
        Assert.Equal(2.0/3.0, vMatrix[1, 1], 1.0e-15);
        Assert.Equal(-1.0/3.0, vMatrix[2, 1], 1.0e-15);
        Assert.Equal(0.0, vMatrix[3, 1]);
        Assert.Equal(0.0, vMatrix[4, 1]);

        columnV = singularValueDecomposition.GetMatrixVColumn(1);
        Assert.Equal(5, columnV.Dimensions);
        Assert.Equal(-2.0 / 3.0, columnV[0], 1.0e-15);
        Assert.Equal(2.0 / 3.0, columnV[1], 1.0e-15);
        Assert.Equal(-1.0 / 3.0, columnV[2], 1.0e-15);
        Assert.Equal(0.0, columnV[3]);
        Assert.Equal(0.0, columnV[4]);

        Assert.Equal(0.0, vMatrix[0, 2]);
        Assert.Equal(0.0, vMatrix[1, 2]);
        Assert.Equal(0.0, vMatrix[2, 2]);
        Assert.Equal(-4.0/5.0, vMatrix[3, 2], 1.0e-15);
        Assert.Equal(3.0/5.0, vMatrix[4, 2], 1.0e-15);

        columnV = singularValueDecomposition.GetMatrixVColumn(2);
        Assert.Equal(5, columnV.Dimensions);
        Assert.Equal(0.0, columnV[0]);
        Assert.Equal(0.0, columnV[1]);
        Assert.Equal(0.0, columnV[2]);
        Assert.Equal(-4.0/5.0, columnV[3], 1.0e-15);
        Assert.Equal(3.0/5.0, columnV[4], 1.0e-15);

        Assert.Equal(2.0 / 3.0, vMatrix[0, 3]);
        Assert.Equal(1.0 / 3.0, vMatrix[1, 3], 1.0e-15);
        Assert.Equal(-2.0 / 3.0, vMatrix[2, 3], 1.0e-15);
        Assert.Equal(0.0, vMatrix[3, 3]);
        Assert.Equal(0.0, vMatrix[4, 3]);

        columnV = singularValueDecomposition.GetMatrixVColumn(3);
        Assert.Equal(5, columnV.Dimensions);
        Assert.Equal(2.0 / 3.0, columnV[0]);
        Assert.Equal(1.0 / 3.0, columnV[1], 1.0e-15);
        Assert.Equal(-2.0 / 3.0, columnV[2], 1.0e-15);
        Assert.Equal(0.0, columnV[3]);
        Assert.Equal(0.0, columnV[4]);

        Assert.Equal(0.0, vMatrix[0, 4]);
        Assert.Equal(0.0, vMatrix[1, 4]);
        Assert.Equal(0.0, vMatrix[2, 4]);
        Assert.Equal(3.0/5.0, vMatrix[3, 4], 1.0e-15);
        Assert.Equal(4.0/5.0, vMatrix[4, 4], 1.0e-15);

        columnV = singularValueDecomposition.GetMatrixVColumn(4);
        Assert.Equal(5, columnV.Dimensions);
        Assert.Equal(0.0, columnV[0]);
        Assert.Equal(0.0, columnV[1]);
        Assert.Equal(0.0, columnV[2]);
        Assert.Equal(3.0 / 5.0, columnV[3], 1.0e-15);
        Assert.Equal(4.0 / 5.0, columnV[4], 1.0e-15);
    }


    [Fact]
    public void TestMethod4()
    {
        // column vector
        NumericMatrix<double> matrixA = new(3, 1);
        matrixA[0, 0] = 4.0;
        matrixA[1, 0] = 5.0;
        matrixA[2, 0] = 6.0;

        SingularValueDecomposition singularValueDecomposition =
            new SingularValueDecomposition(matrixA);
        ReadOnlyNumericVector<double> singularValues = singularValueDecomposition.SingularValues;
        ReadOnlyNumericMatrix<double> uMatrix = singularValueDecomposition.MatrixU;
        ReadOnlyNumericMatrix<double> vMatrix = singularValueDecomposition.MatrixV;
        Assert.Equal(1, singularValues.Dimensions);
        Assert.Equal(8.77496438739212, singularValues[0], 1.0e-14);

        Assert.Equal(3, uMatrix.NumberOfRows);
        Assert.Equal(3, uMatrix.NumberOfColumns);

        ReadOnlyNumericVector<double> columnU = singularValueDecomposition.GetMatrixUColumn(0);
        Assert.Equal(3, columnU.Dimensions);
        Assert.Equal(-0.455842305838552, columnU[0], 1.0e-15);
        Assert.Equal(-0.569802882298190, columnU[1], 1.0e-15);
        Assert.Equal(-0.683763458757828, columnU[2], 1.0e-15);

        columnU = singularValueDecomposition.GetMatrixUColumn(1);
        Assert.Equal(3, columnU.Dimensions);
        Assert.Equal(-0.569802882298190, columnU[0], 1.0e-15);
        Assert.Equal(0.776984551573177, columnU[1], 1.0e-15);
        Assert.Equal(-0.267618538112187, columnU[2], 1.0e-15);

        columnU = singularValueDecomposition.GetMatrixUColumn(2);
        Assert.Equal(3, columnU.Dimensions);
        Assert.Equal(-0.683763458757828, columnU[0], 1.0e-15);
        Assert.Equal(-0.267618538112187, columnU[1], 1.0e-15);
        Assert.Equal(0.678857754265375, columnU[2]);

        Assert.Equal(1, vMatrix.NumberOfRows);
        Assert.Equal(1, vMatrix.NumberOfColumns);

        ReadOnlyNumericVector<double> columnV = singularValueDecomposition.GetMatrixVColumn(0);
        Assert.Equal(1, columnV.Dimensions);
        Assert.Equal(-1.0, columnV[0]);
    }
}
