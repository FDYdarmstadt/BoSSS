#!/usr/bin/env dotnet
#:include ../../../../internal/src/private-hllmnn/FileBasedApps/examples/getbosspad.cs

using System;
using System.Collections.Generic;
using System.Linq;
using ilPSP;
using ilPSP.Utils;
using BoSSS.Platform;
using BoSSS.Foundation;
using BoSSS.Foundation.Grid;
using BoSSS.Foundation.Grid.Classic;
using BoSSS.Foundation.IO;
using BoSSS.Solution;
using BoSSS.Solution.Control;
using BoSSS.Solution.GridImport;
using BoSSS.Solution.Statistic;
using BoSSS.Solution.Utils;
using BoSSS.Solution.Gnuplot;
using BoSSS.Application.XNSE_Solver;
using System.Collections;

// Generated from a notebook; review directives and cell semantics before running.
Init(useFileBasedApp: true);

Markdown("# C# and Jupyter/BoSSSpad introduction");

Markdown("## Whats new?\n\nJupyter Notebook is a scripting environment which, among other languages,\nalso supports C#.\nBoSSSpad is a C#-library which can be used to access BoSSS through Jupyter.\nWhile it is not necessary to be a master-class programmer for the tutorials \nwhich come up, it is required to have some basic knowledge about the C#\nsyntax.\n\nHere, the following topics are covered:\n- Declaration of primitive variables\n- Classes\n- Control Flow\n- Functions, Methods and Delegates\n- Inheritance\n- The execution model of Jupyter Notebook");

Markdown("## Declaration of primitive variables");

Markdown("Normally, a program/application written in C\\# consists of one or more \ntext files (source code, ending with **.cs**) which are read by a \ncompiler and converted into an executable (ending with **.exe**).\n\nIn **Jupyter**, instead, one can enter single statements or snippets of \nC\\# code and execute them on the fly. (These snippets are not complete \nprograms on their own, and they would not compile in the traditional way.)\n\n### Note: \n1. This tutorial can be found in the source code repository as as `CsharpAndBoSSSpad.ipynb`. \n   One can directly load this into Jupyter to interactively work with the following code examples.\n2. First, we need to load the `BoSSSpad.dll` library in order to load BoSSS-specific functions into Jupyter.\n   **In the following line, the reference to `BoSSSpad.dll` is required**. \n   You must either set `#r \"BoSSSpad.dll\"` to something which is appropirate for your computer\n   (e.g. `C:\\Program Files (x86)\\FDY\\BoSSS\\bin\\Release\\net8.0\\BoSSSpad.dll` if you installed the binary distribution),\n   or, if you are working with the source code, you must compile `BoSSSpad` and put it side-by-side to this worksheet file\n   (from the original location in the repository, you can use the scripts `getbossspad.sh`, resp. `getbossspad.bat`).");



Markdown("Any data like single numbers, vectors, strings or composite data objects\n(like the numerical grid) is stored resp. referenced via a \\emph{variable}.\nA variable declaration consists of a type and a name, and reads e.g. as:");

int i;

Markdown("The above statement created a variable named **i** of type \n**int** (for integer numbers). The most commonly used number types in \n*BoSSS* are **int** for integers and **double** for real numbers.\n\nA full list of C\\#-build-in variable types for numbers can be found \nonline (see [integral-types-table](https://docs.microsoft.com/en-us/dotnet/csharp/language-reference/keywords/integral-types-table)\nand\n[floating-point-types-table](https://docs.microsoft.com/en-us/dotnet/csharp/language-reference/keywords/floating-point-types-table))");

Markdown("Next, we assign a value to the new variable:");

i = 9;

Markdown("If we just enter the variable name without semicolon, **BoSSSpad**, resp. Jupyter prompts the variable in \nthe result window (if the variable can anyhow be presented as text):");

Display(i);

Markdown("Declaration and assignment can also be put into a single line:");

double p=2;
double q=3;
double r= (1+(2*1.4)/(1.4+1)*(q*q)*p);
Display(r);
CellBreak();

int j    = 9;
double x = 4.6;

Markdown("Next, we test assign a new value to the already-defined variable **i**:");

i = j + (int)x; // cast x to int; add to j; store result in i
Display(i);

Markdown("Note on the snippet above:\n\n- **x** and **i**, **j** are of different type; therefore, \n      **x** is **cast** to **int**, which truncates the decimal digits,\n      before it can be added and stored as integer.\n- The second line would be an incomplete statement, according to the \n      original, non-interpreted C\\# language -- this would produce a \n      compile error. The C\\# interpreter, instead, produces a text from \n      the last \n      incomplete statement in a snippet.\n- a double-slash **//** starts a comment, i.e. the rest of \n      the line is not interpreted and can contain any text.\n");

Markdown("While assigning **double** to **int** requires a cast operation, \nthe other way works automatically (this is called an **implicit cast**),\nsince very **int** can be represented as **double** (but not \nvice-versa):");

double y = j + x;
Display(y);

Markdown("C\\# defines the standard operations on numbers found in most programming\nlanguages:\n- Increasing a variables value by one:");

y = y + 1;
Display(y);

Markdown("- Or the += notation:");

y += 1;
Display(y);

Markdown("- Even shorter by the ++ operator:");

y++;
Display(y);

Markdown("- Another build-in type is **string**, for representing text:");

string s = "some Text";
CellBreak();

Display(s);

Markdown("Which also supports some (but not all) operators:");

string t = " and more string";
CellBreak();

Display(s + t);
CellBreak();

Display(s + t + ": " + j);

Markdown("\n## Arrays\nFor every type, one can define arrays; e.g. an array of integers is \ndefined and initialized as");

int[] A = new int[5];

Markdown(" The line above creates an array with 5 entries. Initially, all\nentries are set to the default value 0:");

Display(A);

Markdown("One can access and manipulate individual entires by index-brackets; \nNote that C\\# indices (usually) start at zero:");

A[2] = 7;
CellBreak();

Display(A);

Markdown("It is also possible to initialize an array with non-default values:");

string[] B = new string[] { "Zero", "One", "Two" };
CellBreak();

Display(B);

Markdown("\n## Multi-dimensional arrays\n\nC\\# also defines arrays with more than one index, e.g.:\n");

int[,] M = new int[3,4];
M[2,1] = 3;
Display(M);
CellBreak();

MultidimensionalArray Q = MultidimensionalArray.Create(2,2);
Q[1,1] = 1;
Q[0,0] = 1;
Display(Q);

Markdown("In **BoSSS**, there is a separate type for multidimensional arrays of \nreal numbers. \n\nIn contrast to the multidimensional arrays build into C\\#,\ntheir **BoSSS** counterparts offer more operations, e.g.\nreshaping the array or tensor multiplications.\n\nAn array with three dimensions can be initialized as:");

MultidimensionalArray Q3 = MultidimensionalArray.Create(5,3,4);

Markdown("However, a comprehensive introduction of the \n**MultidimensionalArray** type is beyond the scope of this section.\nWe may refer the reader to the API reference\n\n## Classes\n\nSo far, we used only primitive (build-in) datatypes. The core idea of \nobject orientation is to define composite data structures (called \nclasses) upon the primitive types and other classes.\n\nFurthermore, classes provide the concept of encapsulation: any member \nvariable that should be manipulated from code outside of the class \nmust be decorated with the **public** keyword. Otherwise, the member \nis **private** and can only be manipulated form inside the class.\n(This is demonstrated in below)");

// fba:show-definition cell-50

Markdown("One may think of classes as blueprints, which are used to create \nobjects. Whenever the **new** operator is applied to a class, a new \nobject is created in computer memory. This is called **instantiation**.\n\nObjects are accessed via variables, just in the same way as arrays.\n\nWe declare a variable of type **MyVector** and intialize it with an \ninstance of this class:");

MyVector vec = new MyVector();

Markdown("Then, we can manipulate its variables (also called **members**):");

vec.x    = 1.2;
vec.y    = 4.1;
vec.Name = "BoSSS";

Markdown("Each object owns its own space in memory; so when we instantiate a second \nobject of this type, the members of **vec** stay the same:");

MyVector vec2 = new MyVector();
CellBreak();

vec2.x    = -3.1;
vec2.y    = 22.4;
vec2.Name = "Another BoSSS";

Markdown("We see, both objects have their independent variables:");

Display(vec.Name);
CellBreak();

Display(vec2.Name);

Markdown("\n## Member Functions (Methods)\n");

Markdown("The next important idea of object orientation is to bundle data structures\nwith the code which manipulates this data. In imperative\nprogramming languages (e.g. C, FORTRAN, Matlab) these code is organized\nin so-called **functions**, aka. **subroutines**. \n\nIn C\\# such functions are put into the class and they can access all\nvariables in the class, including **private** ones.\nThese functions are often called **methods** or **member functions**.\n\nA function consists of the following parts:\n\n- An optional access modifier, e.g. **public** or **private**; if no \naccess modifier is given, the method is private.\n\n- The type of the value returned by the method; this can be either a \nbuild-in type like **double** or some class. If the method should \nnot return a value, its return type is **void**.\n\n- A function name\n- A list of function arguments, i.e. variables which are used as inputs\nto the function\n- The function body which contains the actual code\n");

// fba:show-definition cell-63
CellBreak();

MyAdvancedVector vecX = new MyAdvancedVector();

Markdown("Next, we demonstrate how to execute member functions of our new class:");

Display(vecX.LengthSquared());
CellBreak();

vecX.Set_xy(2,3);
Display(vecX);
CellBreak();

vecX.Rotate90Deg();
Display(vecX);
CellBreak();

Display(vecX.LengthSquared());

Markdown("\n## Properties\n");

Markdown("Properties are special methods, which look like functions. \nMost of the time, they are used to execute additional code before setting \na variable.");

// fba:show-definition cell-72

Markdown("Again, we instantiate the class:");

PropertiesDemo pProps = new PropertiesDemo();

Markdown("Access to the member variable through methods would work as");

pProps.Set_i1(49);
CellBreak();

Display(pProps.Get_i1());

Markdown("while the property-notation is more compact, but has the same functionality\n(syntactic sugar):");

Display(pProps.I1);
CellBreak();

pProps.I1 = 33;
CellBreak();

Display(pProps.I1);

Markdown("\n## Static functions\n");

Markdown("So far, we always had to instantiate a class to execute its methods.\nNow think e.g. about mathematical functions, like the sinus. In \nlanguages like C or FORTRAN, one would just evaluate them as \n**sin(x)**. \n\nThe designers of C\\# could have allowed functions like in \nC, but decided against it because it would compromise the object-oriented\nsyntax. On the other hand, creating an object before one is able to \nevaluate a sinus function also seems over-complicated. \nThe compromise \nare **static** functions:");

// fba:show-definition cell-84

Markdown("Then, static functions can be involved without instantiating an object:");

Display(StaticDemo.Summation(1, 2));

Markdown("\n## Class libraries and Namespaces\n");

Markdown("Like most programming languages, C\\# also ships with an extensive \nprogramming library (class libraries), \ne.g. to read and save files, mathematical functions,\ngraphical output; \n\nThe full list of standard libraries can be found at [here](https://msdn.microsoft.com/en-us/library/gg145045(v=vs.110).aspx).\n\nThese libraries are collections of classes; they are organized in \n**namespaces**.");

Markdown("Any class within a loaded namespace can be accessed directly; e.g. the \nclasses **Console** and **Math**, which are part of the \n**System** namespace:");

Console.WriteLine("Hello World!");

Markdown("(By the way: the **Console** class, resp. the \n**Console.WriteLine** method is the preffered way to write \ntext output (for non-windowed apps without graphical user interface).\n\nIn **BoSSSpad**, it is very handy if one wants to write more information\nthan just the last object in a snippet.");

Math.Sin(2.0);

Markdown("This is the same as calling the methods by their full \n**namespace path**:");

System.Console.WriteLine("Hello World!");
CellBreak();

System.Math.Sin(2.0);

Markdown("If a namespace is not loaded, its classes must be accessed via their \nfull path, e.g.");

System.Collections.BitArray baFullPath = new System.Collections.BitArray(3);

Markdown("If we load the namespace by the **using** keyword, we can access the **BitArray** class directly:");

BitArray ba = new BitArray(3);

Markdown("Note that, in order to work with a class library, \nit may not be enough to just add a using directive.\nAll libraries are contained in **dll** files, e.g. \n**System.dll** (standard C\\# library) or **BoSSS.Foundation.dll**\n(part of **BoSSS**).\n\nThese files must be loaded before any class from the library can be used.\n(Namespaces are only for the internal organization of the library.)\nInitially, **BoSSSpad** loads a set of libraries which are useful for working\nwith **BoSSS**. \n\nFor most use-cases, this set may be sufficient; however,\nnot that by the **Mono.CSharp.InteractiveBase.LoadAssembly(string)** method, \nit is possible to load further assemblies.");

Markdown("\n## Control Flow\n");

Markdown("Regarding the standard syntax of the language for implementing \na function, C\\# designers tried to stay close to popular\nexisting languages like C, C++ and Java.\n\nIn this tutorial, we briefly discuss two control structures, branches\nand loops. At first, the **if**-branch;\n\nWe use a random number generator create random input data for our \nexample. Therefore, the following snippet runs differently each time\nit is executed:");

Random rnd       = new Random(); // Generate new random number generator object
double randomVal = rnd.NextDouble();
Console.WriteLine("Random number is " + randomVal);
 
// here, the if-clause
if(randomVal > 0.5) { // some condition, which is ether true or false
    // Code that will be executed when the condition is true
    Console.WriteLine("greater than 1/2");    
} else {
    // Code that will be executed when the condition is false
    Console.WriteLine("smaller or equal to 1/2");  
}

Markdown("Next, the **for**-loop. It has three `Arguments':\n\n- An initialization code (**int j = 0**): executed **before** the \nloop starts.\n\n- A runtime condition (**j < J**): this is checked **before** each \niteration of the loop; if it is false, the loop terminates.\n\n- An increment statement (**j++**): this is executed **after** each\niteration of the loop and usually used to increase or decrease some \nvariables value.\n");

int J = 7;
for(int jLoop = 0; jLoop < J; jLoop++) {
    // code which is executed repeatedly 
    double sLoop = Math.Sin(jLoop);
    Console.WriteLine("The sinus of " + jLoop + " is " + sLoop);
}

Markdown("Another kind of loops is the **foreach** statement. It executes\nthe loop body for each element of a list or array:");

double[] SomeValues = new double[] { 1.2, -3.4, 7.3, 3.1, 3.14 };
foreach(double xVal in SomeValues) {
    double sVal = Math.Sin(xVal);
    Console.WriteLine("The sinus of " + xVal + " is " + sVal);
}

Markdown("\n## Functions, Methods and Delegates\n\nIn its heart, C\\# is an object-oriented programming language, and \nmethods are implemented in a imperative style. However, the designers\nalso included concepts from the functional programming model.\n\nA key idea of functional programming is that functions/methods can be \ntreated as variables; such variables are called **delegates**.\n\nIn order to demonstrate the use of delegates, we create a class with \nsome static methods:\n");

// fba:show-definition cell-110

Markdown(" Now, we want to create variables/delegates which **point** to the \n functions/methods defined above. As for any variable declaration, we \n need to specify type and name.\n For functions which have a return type, it works like this:\nNote: the last type in the '< >' - List:\n* first, all arguments of the function\n* finally, the return type ");

Func<int,float,double> delPow2 = DelDemo.Pow2;

Markdown("Then, the method can be called via the delegate:\nNote: the 'f'-suffix is for single precision types; this also shows round-of\nerrors of floating point arithmetics ");

Display(delPow2(2, 1.1f));

Markdown("Functions without a return type (void) are also called **actions**:");

Action<int,double> a = DelDemo.Print;
a(2,1.1f);
CellBreak();

a(1,1.2);

Markdown("By the keyword **delagate**, C\\# designers finally (in the C\\# version \n3.0) reversed their original decision that functions are only allowed \nwithin classes by the introduction of anonymous functions:");

delPow2 = delegate(int x, float z) {
    double retval;
    retval = x*x*z*2.0;
    return retval;
};

Markdown("Now, the variable **delPow2** does not anymore point to the method \n**DelDemo.Pow2**, but to the newly defined, anonymous function:");

delPow2(2, 1.1f);

Markdown("To make notation more compact, a function-like syntax was introduced:");

delPow2 = (x, z) => x*x*z*4.0;
CellBreak();

Display(delPow2(2, 1.1f));

Markdown("Since delegates can be treated as normal variables, they can also be used\nas arguments to other functions; here is a more advanced example,\nan action (no return value) which takes as inputs \nanother action, a function and an integer value:");

Action<Action<int,double>,Func<int,float,double>,int> apply = 
    delegate(Action<int,double> act, Func<int,float,double> fun, int i) {
        float f = 1.0f;
 
        double y = fun(i, f); // apply function 'fun' to argument 'i'
        act(i, y);            // hand both numbers to action 'act'
 
        return; 
    };
CellBreak();

apply(a,delPow2,2);

Markdown("\n## Inheritance\n");

Markdown("As already discussed, classes are blueprints for objects: once a class\nis implemented, it can be used to create an infinite number of \nobjects. Of course, only until the computers memory is full.\n\nThe model of a single blueprint is, however, sometimes a bit inflexible.\nEngineers knew this for a long time: in a group of products, you \nmay have two products that have a lot in common, but also significant\ndifferences regarding some functionality.\n\nObject oriented programming languages provide the concept of inheritance:\nCommon functionality is implemented in a common base class.");

Markdown("First we define some class; functions or properties which are decorated\nas **virtual**");

// fba:show-definition cell-131

Markdown("Now, we derive two classes from **BaseClass**:");

// fba:show-definition cell-133
CellBreak();

// fba:show-definition cell-134

Markdown("As usual, we can instantiate and use **BaseClass**:");

BaseClass b = new BaseClass();
b.Method1();
b.VirtMeth(1); // calls base implementation

Markdown("Of course, we can do the same with **DerivA**; since it is derived from\n**BaseClass**, an object of type **DerivA** can be stored in\n(resp. referenced from) a variable of type **BaseClass**. \n\nIn short, any **DerivA**-object is autamtically also \na **BaseClass**-object, due to inhertance (but not the other way).");

BaseClass bDerived = new DerivA(); // we instantiate an object of type 'DerivA'
                            // but the variable is of type 'BaseClass'.
bDerived.Method1();   // non-overridden functionality: from base implementation
bDerived.VirtMeth(1); // calls override implementation

Markdown("We can also store **DerivB**-objects in variable **b**:");

bDerived = new DerivB();
bDerived.Method1();
bDerived.VirtMeth(1); // 'DerivB.VirtMeth' modifies the internal state of the object,
bDerived.VirtMeth(1); // so the result is different for each call

Markdown("Note: implicitly, all classes in C\\# are derived vom the class \n**ystem.Object**, and has all the methods of this class.");

object o; // The 'object' keyword is a build-in alias for 'System.Object'
o = new BaseClass();
Display(o.ToString());  // 'ToString' is a virtual method of 'System.Object', which,
              // if not overriden only retunrs the name of the class

Markdown("## Abstract Classes\n");

Markdown("In lots of situations, there is no reasonable base-implementation for\na method.");

// fba:show-definition cell-145

Markdown("Note:\n- Virtual methods can be overridden, i.e. the override is optional\n\n- Abstract methods **must** be overridden\n\n- Abstract classes cannot be instantiated, since functionality is missing\n\n- Abstract classes can be used as a variable type\n");

// fba:show-definition cell-147
CellBreak();

AbstractBase abstractObj;   // use 'AbstractBase' as a variable type
abstractObj = new DerivC(); // instantiate a 'DerivC' object, store it in 'a'
abstractObj.VirtMeth(2);    // call the objects methods

Markdown("\n## Interfaces\n");

Markdown("When we finish the concept of abstract classes, we come to classes that \n**only** have abstract members. These are called **interfaces**\nand C\\# has a special keyword for them:");

// fba:show-definition cell-151
CellBreak();

// fba:show-definition cell-152

Markdown("### Note:\nthere is a widly used convention to start interface names with \ncapital letter `I'. This is only a convention, not a rule.\n\nAn important difference between classes and interfaces is, that\nany class can have **only one base-class**, but it can implement\nan **unlimited number of interfaces**:");

// fba:show-definition cell-154

Markdown("Of course, we can instantiate **DerivD** and call any method or \nproperty:");

DerivD d = new DerivD();
d.VirtMeth(1);
d.MethodB();

Markdown("But we can also store the object in references with the interface type:");

IMethodsInterface imd = new DerivD();
imd.MethodA();
imd.MethodB();
CellBreak();

IPropertyInterface ipd = new DerivD();
ipd.Property           = 44;
Display(ipd.Property);

Markdown("The execution model of **BoSSSpad**");

Markdown("The term which describes the execution model of **BoSSSpad** best is \ncalled **read-eval-print-loop (REPL)**:\ncommands are read from the input window, evaluated by the interpreter,\nthe result is printed to the screen and this is repeated in an infinite \nloop (until the app is terminated).\n\nEach time a command is executed, the internal state of the interpreter\nis changed. E.g. new variables or classes are defined. If a variable or  \nclass name is already used, it will be overwritten. The special command\n**restart** resets the interpreter to an initial state.\n\nOn top of that, **BoSSSpad** puts a document model:\nthe user can navigate backward and re-execute any command; this may or \nmay not change the behavior of the entire script. A simple example is:");

Markdown("We are defining an **int** variable:");

int iInt = 9;           // int-definition

Markdown("Next, we overwrite the name **i** with an new variable");

double iDouble = 1.1;      // double-definition

Markdown("And execute some code which depends on **i**, e.g.:");

Markdown("Obviously, if we would navigate back to the \n**int-definition**-statement, re-execute it, but skip the execution\nof the **double-definition** statement, the following statement \nwill behave differently:");

Display(Math.Cos(iDouble));         // depends on last 'i'

Markdown("As we see,...\n\n- the result of a snippet depends on the sequence of previously \n**executed** snippets\n- navigation within the worksheet \\emph{alters the sequence} in which \nsnippets are executed -- this may have side-effects.\n\nThis behavior might seem confusing (and very often, it is). However, \nit is desired because it speeds up the workflow, because it allows to \nalter or correct a script, without (time-consuming) re-evaluation\nof the entire script.\nAs a rule of thumb, take this:\n\n- If we want to alter a snippet above, we only need to re-execute everything\nwhich depends on this snippet. The dependent snippets must be identified \nby the user, which is a good coding exercise.\n- A simple solution is to re-evaluate everything downward of the altered \nsnippet.\n- As an ultima ratio, one should re-execute the entire worksheet.\n");

Markdown("## Further reading\n");

Markdown("Obviously, this minimal tutorial does not cover the entire C\\# language.\nIt should, however, demonstrate everything which is needed to understand\nabout 90\\% of the tutorials in the **BoSSS** handbook.\n\nFinally: there are lots of tutorials on C\\# online. Some of them are \nexcellent, some are not so good. \nAnd: Google is your friend (at least in this respect)...");

BoSSSshell.End();

// fba:definition-start cell-50
class MyVector {
    // public variables. 
    public double x;
    public double y;
    public string Name;
}
// fba:definition-end cell-50

// fba:definition-start cell-63
class MyAdvancedVector {
    // two private variables, which cannot be accessed from outside:
    double x;    
    double y;
 
    // a function which only manipulates internal data, but has neither 
    // a return value nor an input argument:
    public void Rotate90Deg() {
        double temp = x; // back-up x in a local variable
        x           = y; // overwrite x
        y           = -temp; // set y
    }
 
    // a function with an input argument:
    public void Scale(double factor) {
        x *= factor; 
        y *= factor;   
    }
 
    // a function which only returns a value:
    public double LengthSquared() {
        double sqSum = 0;;
        sqSum += x*x; 
        sqSum += y*y; 
        return sqSum; // returning the result of the function   
    }
 
    // a function with multiple input arguments, and a return value;
    // to avoid confusion, it is better to chose names for the input arguments
    // that do not conflict with member variables:
    public double Set_xy(double new_x, double new_y) {
        x = new_x;
        y = new_y;
        return LengthSquared();
    }
}
// fba:definition-end cell-63

// fba:definition-start cell-72
class PropertiesDemo {
    // a private variable:
    int i1;
 
    // reading/setting the value through methods:
    // (old-fashioned)
    public int Get_i1() {
        return i1;    
    }
    public void Set_i1(int new_i1) {
        // here, one can put code to perform additional operations,
        // e.g. check that the passed argument is positive, (if this is desired)    
        i1 = new_i1;
    }
 
    // reading/setting the value i1 through a property
    public int I1 {
        get {
            // the get-part: like a function, 
            //    * no arguments
            //    * returns int
            return i1;
        }    
        set {
            // the set-part: like a function, 
            //    * one argument of type int, vamed value
            //    * no return value/void return value
            i1 = value;
        }
    }
}
// fba:definition-end cell-72

// fba:definition-start cell-84
class StaticDemo {
    // in addition to normal functions, static functions are decorated
    // with the keyword static:
    static public int Summation(int a, int b) {
        return a + b;
    }    
}
// fba:definition-end cell-84

// fba:definition-start cell-110
class DelDemo {
    public static double Pow2(int x, float z) {
        return x*x*z;
    }
    public static void Print(int x, double y) {
        Console.Write("Got the numbers " + x + " and " + y + ".");
    }    
}
// fba:definition-end cell-110

// fba:definition-start cell-131
class BaseClass {
    public int num;     
 
    // this is a normal method, which will be accessible form 
    // any derived class
    public void Method1() {
        Console.WriteLine("BaseClass: Hello from Method1, num is " + num);    
    }
 
    // this is a virtual method, its functionality can be overriden in derived
    // classes
    public virtual void VirtMeth(int i) {
        Console.WriteLine("BaseClass: VirtMethod, i is " + i);
    }
}
// fba:definition-end cell-131

// fba:definition-start cell-133
class DerivA : BaseClass { // indicates that thes class is derived 
                           // from 'BaseClass'
 
    // We can add new members:
    public double SomeVal;
 
    // a private member:
    Random rnd = new Random();
 
    // And override functionality from the base class
    public override void VirtMeth(int i) {
        SomeVal = rnd.NextDouble() + i;
        Console.WriteLine("DerivA: VirtMethod, random value is " + SomeVal);     
    }
}
// fba:definition-end cell-133

// fba:definition-start cell-134
class DerivB : BaseClass {
 
    // Again, some override:
    public override void VirtMeth(int i) {
        num += i; // we can modify members of the base class
        Console.WriteLine("DerivB: VirtMethod, num is " + num);     
    }
}
// fba:definition-end cell-134

// fba:definition-start cell-145
abstract class AbstractBase { // if the class conatains any abstract member,
                              // it must be declared as abstract.
 
    public int num;     
 
    // like above, a normal method:
    public void Method1() {
        Console.WriteLine("AbstractBase: Hello from Method1, num is " + num);    
    }
 
    // this is an abstract method, for which only the 
    // signature (return value, arguments, etc.) is specified, but no 
    // implementation is given:
    public abstract void VirtMeth(int i);
}
// fba:definition-end cell-145

// fba:definition-start cell-147
class DerivC : AbstractBase {
    // we are enforced to override the base method
    public override void VirtMeth(int i) {
        Console.WriteLine("DerivC: VirtMeth, i is " + i);    
    }
}
// fba:definition-end cell-147

// fba:definition-start cell-151
interface IMethodsInterface {
    void MethodA(); // methods in an interface are always public and need   
    void MethodB(); // no modifier.
    public void MethodC() {
        Console.WriteLine("DerivD: MethodA");
    }
}
// fba:definition-end cell-151

// fba:definition-start cell-152
interface IPropertyInterface {
    int Property { get; set; }    
}
// fba:definition-end cell-152

// fba:definition-start cell-154
class DerivD : AbstractBase, IMethodsInterface, IPropertyInterface {
    // form 'AbstractBase'
    public override void VirtMeth(int i) {
        Console.WriteLine("DerivD: VirtMeth, i is " + i);    
    }
 
    // from 'IMethodsInterface'
    public void MethodA() {
        Console.WriteLine("DerivD: MethodA");
    }
    public void MethodB() {
        Console.WriteLine("DerivD: MethodB");
    }
 
    // form 'IPropertyInterface'
    public int Property { 
        get { 
            Console.WriteLine("This is the get property.");
            return num;  
        } 
        set { num = value; }
    }
}
// fba:definition-end cell-154
