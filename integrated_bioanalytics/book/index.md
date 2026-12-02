--- 
title: "Integrated Bioanalytics"
author: "Lucas Busta and members of the Busta lab"
date: "2026-12-02"
site: bookdown::bookdown_site
documentclass: krantz
bibliography: [book.bib, packages.bib]
# url: your book url like https://bookdown.org/yihui/bookdown
# cover-image: path to the social sharing image like images/cover.jpg
description: |
  Integrated Bioanalytics is a book describing how to perform chemical, phylogenetic, genomic, and language model-based analyses.
biblio-style: apalike
csl: chicago-fullnote-bibliography.csl
output:
  bookdown::bs4_book:
    theme:
      primary: "#3860b6" #links  
      base_font: 
        google: 
          family: Lato
      heading_font:
        google:
          family: Montserrat
          wght: 600
      code_font:
        google: 
          family: Roboto Mono
      bg: "#fefefe" #backgrounds
      fg: "#000000" #fonts
    repo: 
      base: https://github.com/thebustalab/thebustalab.github.io/tree/master/integrated_bioanalytics
      branch: main
    includes:
      in_header: style/ga.html
    template: style/bs4_book.html
    css: style/style.css
---



# WELCOME {-}

<!-- start preface-->
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/cover2.png" alt="" width="100%" style="display: block; margin: auto;" />

Integrated Bioanalytics documents methods for chemical, phylogenetic, genomic, and language model-based analyses in R, as well as some basics of scientific writing. It is maintained by Lucas Busta and members of the Busta lab. The table of contents on the left shows what this book covers at this moment. We are often adding new content since the methods we rely on change. Even though the techniques change, the questions we bring to our data tend not to: "Which of my samples are most closely related?", "Which analytes are driving differences among my samples?", "Do my samples fall into definable clusters?", "Are any of my variables related?", and "Are any of these distributions different?". These and related questions define the cores of each chapter.

<!-- In bioanalytical science, we separate, identify, and quantify matter - be it DNA, RNA, proteins, small molecules, or even atoms. To connect our data with the world around us and answer scientific questions, multiple chemical entities must be separated, quantified, and identified. As our ability to collect analytical data expands, so must our ability to effectively analyze that data - whether it's 10 data points or 10,000. Accordingly, this book is built to help us expand out data analysis skills. Each part of the book presents a family of techniques, and every chapter is built around code you can run as you read. This means that the book can be worked through, not just read. -->

<!-- ```{r welcome-chemometrics, fig.align='center', echo=FALSE, include=identical(knitr:::pandoc_to(), 'html'), results="markup"} -->
<!-- knitr:::include_graphics('https://thebustalab.github.io/integrated_bioanalytics/images/chemometrics.jpeg', dpi = NA) -->
<!-- ``` -->


To run the analyses described in this book, there are two ways:

1. Use the live R sandboxes provided in this book. These run entirely in your browser and require no installation. The escape room exercises associated with the book will also work using this method. There are R sandboxes in each chapter, and a <a href="/integrated_bioanalytics/sandbox.html" target="_blank" rel="noopener"><b>general purpose sandbox here</b></a>.

2. Install R, RStudio and the course's R package, phylochemistry, on your own computer. The package brings the custom functions and datasets used throughout the book. If you don't have R, see "installation" in the appendix, which also explains the one-time install of phylochemistry. After that, start each R session (RStudio recommended) by loading the tidyverse and phylochemistry:


``` r
library(tidyverse)
library(phylochemistry)
```

If you are in the Busta Lab, also install and load the lab package, bustalab, as described in the appendix. If you have trouble installing or loading the packages, please reach out to Lucas Busta at: bust0037@d.umn.edu.

Let's get started!

________________________________________________________________________________________________
________________________________________________________________________________________________
________________________________________________________________________________________________

# (PART) DATA VISUALIZATION


# data visualization I {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/tufte_train.jpeg" alt="" width="100%" style="display: block; margin: auto;" />

Data visualization uses the concept of a grammar of graphics to display a dataset as a plot, mapping each variable to the position, color, or size of geometric objects such as points, lines, and bars. This analysis can be used to answer questions such as "How are the values of this variable distributed across the samples?" or "How does this variable vary with that variable across the samples?"

<hr>

Visualization is one of the most fun parts of working with data, and it is usually the first thing we do with a new data set: a plot shows at a glance which samples stand out, which groups differ, and whether the measurements look the way we expected. Most later chapters in this book produce plots (a heat map, a dendrogram, an ordination, a regression line), and in research, figures are how results reach readers in papers, posters and talks. In this chapter we will jump into visualization as quickly as possible, after just a few prerequisites: storing data in objects and filtering it with functions. Then we will learn the core grammar of `ggplot2`, which every one of those later plots is built on. Data visualization is a whole field in and of itself, and it is also rife with "trendy" visuals, misleading visuals, and visuals that look cool but don't actually communicate much information. We will touch on these topics briefly, but will spend most of our time practicing how to represent our data in intuitive and interpretable ways. Let's get started!

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","ggplot2","readr"], datasets: [{ name: "algae_data", url: "/phylochemistry/sample_data/algae_data.csv" }], setup: "suppressMessages({library(dplyr); library(ggplot2); library(readr)})" };
</script>

## objects {-}

In R, data is stored in objects. Objects can be thought of as "files" inside an R session. `phylochemistry` provides a variety of objects for us to work with. Let's look at how to create an object. For this, we can use an arrow: `<-` . The arrow will take something and store it inside an object. For example:


``` r
new_object <- 1
```

Now we've got a new object called `new_object`, and inside of it is the number 1. To look at what's inside an object, we can simply type the name of the object into the console:


``` r
new_object 
## [1] 1
```

Easy! Let's look at one of the objects that comes with our class code base. What are the dimensions of the "algae_data" data set?


``` r
algae_data
## # A tibble: 180 × 5
##    replicate algae_strain harvesting_regime chemical_species
##        <dbl> <chr>        <chr>             <chr>           
##  1         1 Tsv1         Heavy             FAs             
##  2         1 Tsv1         Heavy             saturated_Fas   
##  3         1 Tsv1         Heavy             omega_3_polyuns…
##  4         1 Tsv1         Heavy             monounsaturated…
##  5         1 Tsv1         Heavy             polyunsaturated…
##  6         1 Tsv1         Heavy             omega_6_polyuns…
##  7         1 Tsv1         Heavy             lysine          
##  8         1 Tsv1         Heavy             methionine      
##  9         1 Tsv1         Heavy             essential_Aas   
## 10         1 Tsv1         Heavy             non_essential_A…
## # ℹ 170 more rows
## # ℹ 1 more variable: abundance <dbl>
```

#### concept check {-}

Fill in the blank below to store the number `5` in an object called `my_number`. Then, on a new line, type the name of the object. That tells R to show the contents of the object on the screen.

<div class="webr-cell"><textarea class="webr-code">my_number <- ____
my_number</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="The arrow &lt;- takes the value on the right and stores it in the object named on the left.">
<p class="scq">Self-check: which operator stores a value inside an object in R?</p>
<label><input type="radio"> the arrow, &lt;-</label>
<label><input type="radio"> the double equals, ==</label>
<label><input type="radio"> the plus sign, +</label>
</div>

<hr>

## functions {-}

Excellent - we've got data. Now we need to manipulate it. For this we need functions:

* A function is a command that tells R to perform an action!
* A function begins and ends with parentheses: `this_is_a_function()`
* The stuff inside the parentheses are the details of how the function should perform its action: `run_this_analysis(on_this_data)`

Let's illustrate this with an example. `algae_data` is a pretty big object. For our next chapter on visualization, it would be nice to have a smaller dataset object to work with. Let's use another `tidyverse` command called `filter` to filter the `algae_data` object. We will need to tell the filter command what to filter out using "logical predicates" (things like equal to: `==`, less than: `<`, greater than: `>`, greater-than-or-equal-to: `>=`, etc.). Let's filter `algae_data` so that only rows where the `chemical_species` is equal to `FAs` (fatty acids) are preserved. This will look like `chemical_species == "FAs"`. Here we go:


``` r
filter(algae_data, chemical_species == "FAs")
## # A tibble: 18 × 5
##    replicate algae_strain harvesting_regime chemical_species
##        <dbl> <chr>        <chr>             <chr>           
##  1         1 Tsv1         Heavy             FAs             
##  2         2 Tsv1         Heavy             FAs             
##  3         3 Tsv1         Heavy             FAs             
##  4         1 Tsv1         Light             FAs             
##  5         2 Tsv1         Light             FAs             
##  6         3 Tsv1         Light             FAs             
##  7         1 Tsv2         Heavy             FAs             
##  8         2 Tsv2         Heavy             FAs             
##  9         3 Tsv2         Heavy             FAs             
## 10         1 Tsv2         Light             FAs             
## 11         2 Tsv2         Light             FAs             
## 12         3 Tsv2         Light             FAs             
## 13         1 Tsv11        Heavy             FAs             
## 14         2 Tsv11        Heavy             FAs             
## 15         3 Tsv11        Heavy             FAs             
## 16         1 Tsv11        Light             FAs             
## 17         2 Tsv11        Light             FAs             
## 18         3 Tsv11        Light             FAs             
## # ℹ 1 more variable: abundance <dbl>
```

Cool! Now it's just showing us the 18 rows where the chemical_species is fatty acids (FAs). Let's write this new, smaller dataset into a new object. For that we use `<-`, remember?


``` r
algae_data_small <- filter(algae_data, chemical_species == "FAs")
algae_data_small
## # A tibble: 18 × 5
##    replicate algae_strain harvesting_regime chemical_species
##        <dbl> <chr>        <chr>             <chr>           
##  1         1 Tsv1         Heavy             FAs             
##  2         2 Tsv1         Heavy             FAs             
##  3         3 Tsv1         Heavy             FAs             
##  4         1 Tsv1         Light             FAs             
##  5         2 Tsv1         Light             FAs             
##  6         3 Tsv1         Light             FAs             
##  7         1 Tsv2         Heavy             FAs             
##  8         2 Tsv2         Heavy             FAs             
##  9         3 Tsv2         Heavy             FAs             
## 10         1 Tsv2         Light             FAs             
## 11         2 Tsv2         Light             FAs             
## 12         3 Tsv2         Light             FAs             
## 13         1 Tsv11        Heavy             FAs             
## 14         2 Tsv11        Heavy             FAs             
## 15         3 Tsv11        Heavy             FAs             
## 16         1 Tsv11        Light             FAs             
## 17         2 Tsv11        Light             FAs             
## 18         3 Tsv11        Light             FAs             
## # ℹ 1 more variable: abundance <dbl>
```

Here are a variety of ways to filter:

`filter(<data>, <variable> < 18)` ## less than 18

`filter(<data>, <variable> <= 18)` ## less than or equal to 18

`filter(<data>, <variable> > 18)` ## greater than 18

`filter(<data>, <variable> >= 18)` ## greater than or equal to 18

`filter(<data>, <variable> == 18)` ## equal to 18

`filter(<data>, <variable> != 18)` ## not equal to 18

`filter(<data>, <variable> == 18 | <variable> == 19)` ## equal to 18 or 19

`filter(<data>, <variable> %in% c(18, 19, 20))` ## equal to 18 or 19 or 20

#### concept check {-}

Fill in the blank below so that only rows where `chemical_species` equals `"FAs"` are kept, then press Run to see the output of the filter.

<div class="webr-cell"><textarea class="webr-code">filter(algae_data, chemical_species == ____)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Inside filter(), == tests for equality. A single = would try to assign, and &lt;- is the assignment arrow.">
<p class="scq">Self-check: inside <code>filter()</code>, which operator tests whether two values are equal?</p>
<label><input type="radio"> a single equals, =</label>
<label><input type="radio"> a double equals, ==</label>
<label><input type="radio"> the arrow, &lt;-</label>
</div>

<hr>

## ggplot & geoms {-}

Now we have a nice, small table that we can use to practice data visualization. For visualization, we're going to use `ggplot2` - a powerful set of commands for plot generation. 

There are three steps to setting up a ggplot:

1. **Define the data to be used.**

We do this using the ggplot function's data argument. When we run that line, it just shows a gray plot space. Why is this? It's because all we've done is tell ggplot that (i) we want to make a plot and (ii) what data should be used. We haven't explained how to represent features of the data using ink.


``` r
ggplot(data = algae_data_small)
```

<img src="index_files/figure-html/unnamed-chunk-68-1.png" alt="" width="50%" style="display: block; margin: auto;" />

2. **Define how the variables map onto the axes.**

This is called aesthetic mapping and is done with the `aes()` function. `aes()` should be placed inside the `ggplot` command. Now when we run it, we get our axes!


``` r
ggplot(data = algae_data_small, aes(x = algae_strain, y = abundance))
```

<img src="index_files/figure-html/unnamed-chunk-69-1.png" alt="" width="50%" style="display: block; margin: auto;" />

3. **Use geometric shapes to represent other variables in the data.**

Map the variables onto the geometric features of the shapes. To define which shape should be used, use a `geom_*` command. Some options are, for example, `geom_point()`, `geom_boxplot()`, and `geom_violin()`. These functions should be added to the plot using the `+` sign. We can use a new line to keep the code from getting too wide, just make sure the `+` sign is at the end of the top line. Let's try it:


``` r
ggplot(data = algae_data_small, aes(x = algae_strain, y = abundance)) +
  geom_point()
```

<img src="index_files/figure-html/unnamed-chunk-70-1.png" alt="" width="50%" style="display: block; margin: auto;" />

In the same way that we mapped variables in our dataset to the plot axes, we can map variables in the dataset to the geometric features of the shapes we are using to represent our data. For this, again, use `aes()` to map the variables onto the geometric features of the shapes:


``` r
ggplot(data = algae_data_small, aes(x = algae_strain, y = abundance)) + 
  geom_point(aes(color = harvesting_regime))
```

<img src="index_files/figure-html/unnamed-chunk-71-1.png" alt="" width="50%" style="display: block; margin: auto;" />

#### concept check {-}

First make the small algae table by filling in the blank (first window below), then plot it (second window below). Edit the code and press Run.

<div class="webr-cell"><textarea class="webr-code">algae_data_small <- algae_data %>%
  filter(chemical_species == _____)
head(algae_data_small)</textarea></div>

<div class="webr-cell"><textarea class="webr-code">ggplot(algae_data_small, aes(x = _____, y = _____)) +
  geom_point(aes(color = harvesting_regime), size = 4)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="color is mapped inside aes() to harvesting_regime, so the point colors show the harvesting regime.">
<p class="scq">Self-check: in the plot above, what does the point <b>color</b> represent?</p>
<label><input type="radio"> the algae strain</label>
<label><input type="radio"> the harvesting regime</label>
<label><input type="radio"> the abundance</label>
</div>

In the plot above, the points are a bit small. How could we fix that? We can modify the features of the shapes by adding additional arguments to the `geom_*()` functions. To change the size of the points created by the `geom_point()` function, we need to add the `size = ` argument. IMPORTANT! Please note that when we map a feature of a shape to a *variable* in our data (as we did with color/harvesting regime, above) then it goes *inside* aes(). In contrast, when we map a feature of a shape to a *constant*, it goes *outside* aes(). Here's an example:


``` r
ggplot(data = algae_data_small, aes(x = algae_strain, y = abundance)) + 
  geom_point(aes(color = harvesting_regime), size = 5)
```

<img src="index_files/figure-html/unnamed-chunk-72-1.png" alt="" width="50%" style="display: block; margin: auto;" />

One powerful aspect of `ggplot` is the ability to quickly change mappings to see if alternative plots are more effective at bringing out the trends in the data. For example, we could modify the plot above by switching how harvesting_regime is mapped:


``` r
ggplot(data = algae_data_small, aes(x = algae_strain, y = abundance)) +
  geom_point(aes(size = harvesting_regime), color = "black")
```

<img src="index_files/figure-html/unnamed-chunk-73-1.png" alt="" width="50%" style="display: block; margin: auto;" />

**Important note:** Inside the `aes()` function, map aesthetics (the features of the geom's shape) to a *variable*. Outside the `aes()` function, map aesthetics to *constants*. This shows up in the above two plots - in the first one, color is inside `aes()` and mapped to the variable called harvesting_regime, while size is outside the `aes()` call and is set to the constant 5. In the second plot, the situation is reversed, with size being inside the `aes()` function and mapped to the variable harvesting_regime, while color is outside the `aes()` call and is mapped to the constant "black".

We can also stack geoms on top of one another by using multiple `+` signs. We also don't have to assign the same mappings to each geom.


``` r
ggplot(data = algae_data_small, aes(x = algae_strain, y = abundance)) + 
  geom_violin() +
  geom_point(aes(color = harvesting_regime), size = 5)
```

<img src="index_files/figure-html/unnamed-chunk-74-1.png" alt="" width="50%" style="display: block; margin: auto;" />

As is probably clear by now, there are lots of mappings that can be done, and lots of different ways to look at the same data!


``` r
ggplot(data = algae_data_small, aes(x = algae_strain, y = abundance)) +
  geom_violin(aes(fill = algae_strain)) +
  geom_point(aes(color = harvesting_regime, size = replicate))
```

<img src="index_files/figure-html/unnamed-chunk-75-1.png" alt="" width="50%" style="display: block; margin: auto;" />


``` r
ggplot(data = algae_data_small, aes(x = algae_strain, y = abundance)) +
  geom_boxplot()
```

<img src="index_files/figure-html/unnamed-chunk-76-1.png" alt="" width="50%" style="display: block; margin: auto;" />

#### concept check {-}

Fill in the blank with the geom that draws points, so each measurement shows up as a dot. Press Run.

<div class="webr-cell"><textarea class="webr-code">ggplot(algae_data, aes(x = algae_strain, y = abundance)) +
  ____</textarea></div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

<!--
## markdown {-}

Now that we are able to filter our data and make plots, we are ready to make reports to show others the data processing and visualization that we are doing. For this, we will use R Markdown. You can open a new markdown document in RStudio by clicking: `File -> New File -> R Markdown`. You should get a template document that compiles when you press "knit".

Customize this document by modifying the title, and add `author: "your_name"` to the header. Delete all the content below the header, then compile again. You should get a page that is blank except for the title and the author name.

You can think of your markdown document as a stand-alone R Session. This means you will need to load our class code base into each new markdown document you create. You can do this by adding a "chunk" of R code. That looks like this:

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/markdown_1.png" alt="" width="100%" style="display: block; margin: auto;" />

You can compile this document into a pdf. We can also run R chunks right inside the document and create figures. You should notice a few things when you compile this document:

1. Headings: When you compile that code, the "# My first analysis" creates a header. You can create headers of various levels by increasing the number of hashtags you use in front of the header. For example, "## Part 1" will create a subheading, "### Part 1.1" will create a sub-subheading, and so on.

2. Plain text: Plain text in an R Markdown document creates a plain text entry in your compiled document. You can use this to explain your analyses and your figures, etc.

3. You can modify the output of a code chunk by adding arguments to its header. Useful arguments are fig.height, fig.width, and fig.cap. Dr. Busta will show you how to do this in class.
-->

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/3_datavis_1.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/3_datavis_1_flowchart.png" alt="Choosing a geom and where a feature goes. This decision flowchart starts from the kind of variables on the x and y axes and ends at the geoms taught in this chapter and at whether a feature goes inside or outside aes(). Yellow boxes are questions about the data or the plot and green boxes are recommended commands." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-78)Choosing a geom and where a feature goes. This decision flowchart starts from the kind of variables on the x and y axes and ends at the geoms taught in this chapter and at whether a feature goes inside or outside aes(). Yellow boxes are questions about the data or the plot and green boxes are recommended commands.</p>
</div>

Objects store data (like: `my_object <- 7`), and functions act on it: `filter()` keeps only the rows that meet a logical condition, such as `filter(my_data, chemical_species == "FAs")`. A ggplot is then built in three steps: name the data with `ggplot(data = ...)`, map variables onto the axes with `aes()`, and add one or more geoms with `+`. Geoms are geometric objects with features (size, color, shape, etc.). A feature mapped to a **variable** in the data goes **inside** `aes()` (`geom_point(aes(color = harvesting_regime))`), and a feature set to a **constant** goes **outside** `aes()` (`geom_point(size = 5)`). Swapping mappings around is cheap, so it is worth trying a few to see which plot best communicates the aspect of your data that you are interested in.

:::

| Function or operator | What it does | What we vary |
|---|---|---|
| `<-` | stores a value or a result in an object | the object name on the left |
| `filter()` | keeps only the rows that meet a condition | the condition: `==`, `!=`, `<`, `<=`, `>`, `>=`, `%in% c(...)` |
| `ggplot()` | starts a plot and names the data | `data =` |
| `aes()` | maps variables onto the axes and onto features of the shapes | `x`, `y`, `color`, `size`, `fill` |
| `+` | adds a geom to the plot, and several geoms can be stacked | end the line with `+` to continue on the next |
| `geom_point()` | draws one point per observation | `aes(color = ...)`, `aes(size = ...)`, or constants such as `size = 5`, `color = "black"` |
| `geom_violin()` | draws the spread of values in each group | `aes(fill = ...)` |
| `geom_boxplot()` | draws a box plot for each group | nothing extra in this chapter |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/data_vis/alaska/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/data_vis/alaska/cover.png" alt="Signal in the Cold cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/data_vis/alaska/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Signal in the Cold</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Data Visualization &middot; filtering + plotting</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">A remote field station on a frozen Alaskan lake. Filter and plot the survey data to save a lost pilot.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/data_vis/hawaii/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/data_vis/hawaii/cover.png" alt="Saltwater Intrusion cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/data_vis/hawaii/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Saltwater Intrusion</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Data Visualization &middot; filtering + plotting</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">A coastal field campaign in Hawai&lsquo;i. Filter and plot aquifer chemistry to find where the sea is pushing in.</div>
</div>
</div>
</div>

<hr>

<!-- Legacy pdf-report version of these exercises (kept dormant; the interactive rooms above are the live version). -->

<!-- ## exercises {-}

In this set of exercises we're going to practice filtering and plotting data in R Markdown. We're going to work with two datasets: (i) algae_data and (ii) alaska_lake_data. **For these exercises, you will write your code and answers to all questions in an R Markdown report, compile it as a pdf, and submit it on Canvas. If you have any questions please let me know**

Some pointers:

- If your code goes off the page, don't be afraid to wrap it across multiple lines, as shown in some of the examples.

- Don't be afraid to put the variable with the long elements / long text on the y-axis and the continuous variable on the x-axis.

### algae {-}

1. You will have `algae_data` stored in an object called `algae_data` as soon as you run `library(phylochemistry)`. For this question, filter the data so that only entries are shown for which the `chemical_species` is "FAs" (remember that quotes are needed around FAs here!). What are the dimensions (i.e. number of rows and columns) of the resulting dataset?



2. Now filter the original dataset (`algae_data`) so that only entries for the `algae_strain` "Tsv1" are shown. What are the dimensions of the resulting dataset?



3. Now filter the original dataset (`algae_data`) so that only entries with an abundance greater than 250 are shown. Note that `>` can be used in the filter command instead of `==`, and that numbers inside a filter command do not require quotes around them. What are the dimensions of the resulting dataset?



4. Use the original dataset (`algae_data`) to make a ggplot that has `algae_strain` on the x axis and `abundance` on the y axis. Remember about `aes()`. Use points (`geom_point()`) to represent each compound. You don't need to color the points. Which algae strain has the most abundant compound out of all the compounds in the dataset?



5. Make a ggplot that has `abundance` on the x axis and `chemical_species` on the y axis. Use points to represent each compound. You don't need to color the points. Generally speaking, what are the two most abundant classes of chemical species in these algae strains? (FAs/Fas stand for fatty acids, AAs/Aas stand for amino acids.)



6. I am going to show you an example of how you can filter and plot at the same time. To do this, we nest the filter command inside ggplot's data argument:


``` r
ggplot(
  data = filter(algae_data, chemical_species == "essential_Aas"),
  aes(x = algae_strain, y = abundance)) +
geom_point()
```

<img src="index_files/figure-html/unnamed-chunk-85-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Using the above as a template, make a plot that shows just `omega_3_polyunsaturated_Fas`, with algae_strain on the x axis, and abundance on the y axis. Color the points so that they correspond to `harvesting_regime`. Remember that mapping a feature of a shape onto a variable must be done inside `aes()`. Change the plot so that all the points are size = 5. Remember that mapping features of a shape to a constant needs to be done outside `aes()`. Which harvesting regime leads to higher levels of `omega_3_polyunsaturated_Fas`?



7. Use a combination of filtering and plotting to show the abundance of the different chemical species in just the `algae_strain` called "Tsv1". Use an x and y axis, as well as points to represent the measurements. Make point size correspond to the replicate, and color the points according to harvesting regime.



8. Make a plot that checks to see which `chemical_species` were more abundant under light as opposed to heavy `harvesting_regime` in all three replicates. Use filtered data so that just one `algae_strain` is shown, an x and a y axis, and points to represent the measurements. Make the points `size = 5` and also set the point's `alpha = 0.6`. The points should be colored according to harvesting_regime. Make 3 plots, one for each strain of algae.







9. Take the code that you made for the question above. Remove the filtering. Add the following line to the end of the plot: `facet_grid(.~algae_strain)`. Remember that adding things to plots is done with the `+` sign, so your code should look something like:


``` r
ggplot(data = algae_data, aes(x = <something>, y = <something else>)) +
  geom_point(aes(<some things>), <some here too>) +
  facet_grid(.~algae_strain)
```



Also try, instead of `facet_grid(.~algae_strain)`, `facet_grid(algae_strain~.)` at the end of you plot command. (note the swap in the position of the `.~` relative to `algae_strain`). This means your code should look something like:


``` r
ggplot(data = algae_data, aes(x = <something>, y = <something else>)) +
  geom_point(aes(<some things>), <some here too>) +
  facet_grid(algae_strain~.)
```



What advantages does this one extra line (i.e. facet_grid) provide over what you had to do in question 8?

### alaska lakes {-}

1. Use R to view the first few lines of the `alaska_lake_data` dataset. Do your best to describe, in written format, the kind of data that are in this data set.



2. How many variables are in the Alaska lakes dataset?



3. Filter the data set so only meausurements of free elements (i.e. element_type is "free") are shown. Remember, it's `==`, not `=`. What are the dimensions of the resulting dataset?



4. Make a plot that shows the water temperatures of each lake. Don't worry if you get a warning message from R about "missing values". Which is the hottest lake? The coolest?



5. Make a plot that shows the water temperature of each lake. The x axis should be `park`, the y axis `water temp`. Add geom_violin() to the plot first, then geom_point(). Make the points size = 5. Color the points according to water_temp. Which park has four lakes with very similar temperatures?



6. From the plot you made for question 5, it should be apparent that there is one lake in NOAT that is much warmer than the others. Filter the data so that only entries from `park == "NOAT"` are shown (note the double equals sign and the quotes around NOAT...). Combine this filtering with plotting and use geom_point() to make a plot that shows which specific lake that is.



7. Make a plot that shows which lake has the highest abundance of sulfur.



8. Make a plot that uses geom_point(). Set the "shape" aesthetic of the points to 21, i.e. `geom_point(aes(...), shape = 21)`. This gives you access to a new aesthetics: `fill`. It also changes the behavior of the `color` aesthetic slightly, in that it now controls border color, not the internal color. Here is an example (though it doesn't make a very nice plot):


``` r
ggplot(
  data = filter(alaska_lake_data, lake == "Lake_Narvakrak"),
  aes(x = lake, y = mg_per_L)
) +
  geom_point(
    shape = 21, size = 10,
    color = "black", fill = "green"
  )
```

<img src="index_files/figure-html/unnamed-chunk-102-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Now we have lots of aesthetics we can map to: x, y, size, color, and fill (leave shape set to 21 for now). Make a plot of your own design. It should include filtering, and all the aesthetics listed above, though whether you map them to a variable or a constant is up to you.



When you are done with this plot, take a screen shot of it. Go to [THIS GOOGLE SHEET](https://docs.google.com/presentation/d/1G0BJ_qye9a_HAPLktFytj66qSj20BjoUOTKtjmCyuN0/edit?usp=sharing), make a slide for yourself (you don't have to include your name), and paste your screen shot there. Add a small caption that explains how your variables are mapped. -->

<hr>

## further reading {-}

- [R for Data Science: Data transformation](https://r4ds.hadley.nz/data-transform). The dplyr chapter of Wickham and Grolemund's book, covering `filter`, `select`, and the other core verbs for reshaping data before plotting.

- [dplyr cheat sheet](https://rstudio.github.io/cheatsheets/data-transformation.pdf). A one-page visual reference for the dplyr data-manipulation verbs, handy to keep open while filtering.

- [ggplot2 cheat sheet](https://rstudio.github.io/cheatsheets/data-visualization.pdf). A compact overview of the ggplot2 grammar (geoms, aesthetics, facets), useful for recalling syntax at a glance.

- [R Markdown: The Definitive Guide](https://bookdown.org/yihui/rmarkdown/). Xie, Allaire, and Grolemund's reference for authoring reproducible reports, covering chunk options, output formats, and document structure.

- [R Markdown cheat sheet](https://rstudio.github.io/cheatsheets/rmarkdown.pdf). A two-page summary of R Markdown syntax and knitr chunk options for quickly formatting reports.

<hr>

<!-- end -->

<!-- start data visualization II -->


# data visualization II {-}

Data visualization II uses the concept of layered plot components to prepare a plot for presentation, adding geoms such as trend lines and heat maps, dividing the data into panels with facets, controlling axes, colors, and non-data elements with scales and themes, and combining multiple plots into one figure with subplots. This chapter's content can be used to answer questions such as "Does the relationship between these two variables appear the same in each subset of the data?" or "Which samples have high or low values of which variables?"

<hr>

In the last chapter we learned the core grammar of ggplot: pick the data, map variables to the axes with `aes()`, and choose one or more geometric objects to represent the data with a `geom_*()`. That trio is enough to make a quick plot for ourselves, but a figure for a lab report, a poster or a paper has to do more: show the trend through two continuous measurements, lay out a whole table of abundances as a heat map, compare subsets side by side in panels, and read cleanly to someone who has never seen the data. These tools come back in many of the later chapters, wherever a result has to be shown to someone else. In this chapter we will look at (i) more geoms, (ii) how to split a plot into small multiples with facets, (iii) how to adjust the appearance of scales, (iv) control the non-data parts of a plot with themes, and (v) stitch several plots together into one figure. Together these take a plot from one that simply works to one that is genuinely nice to look at.

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","ggplot2","readr","ggrepel","RColorBrewer","cowplot"], datasets: [{ name: "solvents", url: "/phylochemistry/sample_data/solvents.csv" }, { name: "algae_data", url: "/phylochemistry/sample_data/algae_data.csv" }, { name: "alaska_lake_data", url: "/phylochemistry/sample_data/alaska_lake_data.csv" }], setup: "suppressMessages({library(dplyr); library(ggplot2); library(readr); library(ggrepel); library(RColorBrewer); library(cowplot)})" };
</script>

## more geoms {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/chart_suggestions.jpeg" alt="" width="100%" style="display: block; margin: auto;" />

We've looked at how to filter data and map variables in our data to geometric shapes to make plots. Let's have a look at a few more things. For these examples, we're going to use the data set called `solvents`. These examples introduce two new geoms. The first, `geom_smooth()`, is used when there are two continuous variables. It is particularly nice when geom_point() is stacked on top of it.


``` r
ggplot(data = solvents, aes(x = boiling_point, y = vapor_pressure)) + 
  geom_smooth() +
  geom_point()
## `geom_smooth()` using method = 'loess' and formula = 'y ~
## x'
```

<img src="index_files/figure-html/unnamed-chunk-149-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Also, please be aware of `geom_tile()`, which is nice for situations with two discrete variables and one continuous variable. `geom_tile()` makes what are often referred to as heat maps. Note that `geom_tile()` is somewhat similar to `geom_point(shape = 21)`, in that it has both `fill` and `color` aesthetics that control the fill color and the border color, respectively.


``` r
ggplot(
  data = filter(algae_data, harvesting_regime == "Heavy"),
  aes(x = algae_strain, y = chemical_species)
) + 
  geom_tile(aes(fill = abundance), color = "black", linewidth = 1)
```

<img src="index_files/figure-html/unnamed-chunk-150-1.png" alt="" width="100%" style="display: block; margin: auto;" />

These examples should illustrate that there is, to some degree, correspondence between the type of data being plotted (number of discrete and continuous variables) and the types of geoms that can effectively be used to represent the data.

Two more geoms are worth knowing at this stage, because they place text directly onto the plot. The first, `geom_text()`, draws a piece of text at each data point. To use it, map a variable to the `label` aesthetic and ggplot prints it. This is enormously useful for knowing *which* point is which, rather than just where the points sit. Let's go back to the `solvents` scatter plot from earlier and label each point with the name of the solvent:


``` r
ggplot(data = solvents, aes(x = boiling_point, y = vapor_pressure)) +
  geom_point() +
  geom_text(aes(label = solvent))
```

<img src="index_files/figure-html/unnamed-chunk-151-1.png" alt="" width="100%" style="display: block; margin: auto;" />

That works, but with this many points the labels overlap and can be a bit unreadable. The `ggrepel` package largely solves this with `geom_text_repel()`, a near drop-in replacement that gently nudges the labels away from each other:


``` r
library(ggrepel)

ggplot(data = solvents, aes(x = boiling_point, y = vapor_pressure)) +
  geom_point() +
  geom_text_repel(aes(label = solvent))
```

<img src="index_files/figure-html/unnamed-chunk-152-1.png" alt="" width="100%" style="display: block; margin: auto;" />

#### concept check {-}

Stack the points on top of the smoothed line by filling in the blank with the geom that draws a point at each observation. Then press Run.

<div class="webr-cell"><textarea class="webr-code">ggplot(solvents, aes(x = boiling_point, y = vapor_pressure)) +
  geom_smooth() +
  ____</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="geom_tile() draws a filled rectangle for each x/y combination, so it can carry two discrete variables plus a continuous fill &mdash; a heat map. geom_smooth() fits a trend line and geom_point() draws single points.">
<p class="scq">Self-check: which geom makes a heat map, ideal for two discrete variables and one continuous variable?</p>
<label><input type="radio"> geom_smooth()</label>
<label><input type="radio"> geom_point()</label>
<label><input type="radio"> geom_tile()</label>
</div>

<hr>

## facets {-}

It is possible to map variables in the dataset to more than the geometric features of shapes (i.e. geoms). One very common way of doing this is with facets. Faceting creates small multiples of the plot, each of which shows a different subset of the data based on a chosen categorical variable. Let's check it out.

Here, we can facet in the horizontal direction:

``` r
ggplot(data = algae_data, aes(x = algae_strain, y = chemical_species)) + 
  geom_tile(aes(fill = abundance), color = "black") + 
  facet_grid(.~replicate)
```

<img src="index_files/figure-html/unnamed-chunk-153-1.png" alt="" width="100%" style="display: block; margin: auto;" />

We can facet in the vertical direction:

``` r
ggplot(data = algae_data, aes(x = algae_strain, y = chemical_species)) + 
  geom_tile(aes(fill = abundance), color = "black") + 
  facet_grid(replicate~.)
```

<img src="index_files/figure-html/unnamed-chunk-154-1.png" alt="" width="100%" style="display: block; margin: auto;" />

And we can do both at the same time:

``` r
ggplot(data = algae_data, aes(x = algae_strain, y = chemical_species)) + 
  geom_tile(aes(fill = abundance), color = "black") + 
  facet_grid(harvesting_regime~replicate)
```

<img src="index_files/figure-html/unnamed-chunk-155-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Faceting is a great way to describe more variation in a plot without having to make the geoms more complicated. For situations that call for lots and lots of facets, consider `facet_wrap` instead of `facet_grid`:



``` r
ggplot(data = algae_data, aes(x = replicate, y = algae_strain)) + 
  geom_tile(aes(fill = abundance), color = "black") +
  facet_wrap(chemical_species~.)
```

<img src="index_files/figure-html/unnamed-chunk-156-1.png" alt="" width="100%" style="display: block; margin: auto;" />

#### concept check {-}

Fill in the blank so the heat map is split into one panel per `replicate`, arranged in a row. Press Run.

<div class="webr-cell"><textarea class="webr-code">ggplot(algae_data, aes(x = algae_strain, y = chemical_species)) +
  geom_tile(aes(fill = abundance), color = "black") +
  facet_grid(. ~ ____)</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Faceting draws small multiples: it splits the data by a categorical variable and draws one panel per level, so you can compare subsets side by side.">
<p class="scq">Self-check: what does faceting do to your plot?</p>
<label><input type="radio"> splits it into small multiples, one panel per category</label>
<label><input type="radio"> adds a trend line through all the points</label>
<label><input type="radio"> changes the color palette of the fill scale</label>
</div>

<hr>

## scales {-}

Every aesthetic mapping (e.g. aes(x = algae_strain)) defines a new scale that is added to the plot. The `scale_*` family of commands controls these scales. Consider our faceting example above. In it, we use `geom_tile(aes(fill = abundance))` to map the abundance variable to the fill aesthetic of the tiles. This creates a scale called `fill` that we can adjust using `scale_fill_*`. In this case, fill is mapped to a continuous variable and so the fill scale is a color gradient. Therefore, `scale_fill_gradient()` is the command we need to change it. Remember that typing `?scale_fill_` into the console will point to relevant help topics that provide more detail. Another option is to google: "How to modify color scale ggplot geom_tile", which will turn up a wealth of help.


``` r
ggplot(data = algae_data, aes(x = algae_strain, y = chemical_species)) + 
  geom_tile(aes(fill = abundance), color = "black") + 
  facet_grid(harvesting_regime~replicate) +
  scale_fill_gradient(low = "white", high = "black") +
  theme_classic()
```

<img src="index_files/figure-html/unnamed-chunk-157-1.png" alt="" width="100%" style="display: block; margin: auto;" />

The color scales provided by RColorBrewer are a particularly useful type of scale:


``` r
library(RColorBrewer)
display.brewer.all()
```

<img src="index_files/figure-html/unnamed-chunk-158-1.png" alt="" width="100%" style="display: block; margin: auto;" />

``` r
ggplot(mtcars) +
  geom_point(
    aes(x = mpg, y = factor(cyl), fill = factor(carb)), 
    shape = 21, size = 6
  ) +
  scale_fill_brewer(palette = "Set1")
```

<img src="index_files/figure-html/unnamed-chunk-159-1.png" alt="" width="100%" style="display: block; margin: auto;" />
  
#### concept check {-}

The fill is mapped to a continuous variable, so its scale is a color gradient. Fill in the blank to set the high end of the gradient to the color `"black"`, then press Run.

<div class="webr-cell"><textarea class="webr-code">ggplot(algae_data, aes(x = algae_strain, y = chemical_species)) +
  geom_tile(aes(fill = abundance), color = "black") +
  scale_fill_gradient(low = "white", high = ____)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="A continuous variable mapped to fill produces a color gradient, adjusted with scale_fill_gradient(). scale_fill_brewer() is for discrete fills; scale_x_continuous() controls the x axis, not the fill.">
<p class="scq">Self-check: which command adjusts a continuous <code>fill</code> color gradient?</p>
<label><input type="radio"> scale_x_continuous()</label>
<label><input type="radio"> scale_fill_gradient()</label>
<label><input type="radio"> scale_fill_brewer()</label>
</div>

<hr>

## themes {-}

So far we've just looked at how to control the means by which the *data* is represented on the plot. There are also components of the plot that are, strictly speaking, not *data* per se, but rather non-data ink. These are controlled using the `theme()` family of commands. There are two ways to go about this.

`ggplot` comes with a handful of built-in "complete themes". These will change the appearance of plots with respect to the non-data ink. Compare the following plots:


``` r
ggplot(data = solvents, aes(x = boiling_point, y = vapor_pressure)) + 
  geom_smooth() +
  geom_point() +
  theme_classic()
## `geom_smooth()` using method = 'loess' and formula = 'y ~
## x'
```

<img src="index_files/figure-html/unnamed-chunk-160-1.png" alt="" width="100%" style="display: block; margin: auto;" />


``` r
ggplot(data = solvents, aes(x = boiling_point, y = vapor_pressure)) + 
  geom_smooth() +
  geom_point() +
  theme_dark()
## `geom_smooth()` using method = 'loess' and formula = 'y ~
## x'
```

<img src="index_files/figure-html/unnamed-chunk-161-1.png" alt="" width="100%" style="display: block; margin: auto;" />
  

``` r
ggplot(data = solvents, aes(x = boiling_point, y = vapor_pressure)) + 
  geom_smooth() +
  geom_point() +
  theme_void()
## `geom_smooth()` using method = 'loess' and formula = 'y ~
## x'
```

<img src="index_files/figure-html/unnamed-chunk-162-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Individual components of themes can also be changed. This can be a bit tricky, but running `?theme()` explains it all. Here is an example (and google will provide many, many more).


``` r
ggplot(data = solvents, aes(x = boiling_point, y = vapor_pressure)) + 
  geom_smooth() +
  geom_point() +
  theme(
    text = element_text(size = 20, color = "black")
  )
## `geom_smooth()` using method = 'loess' and formula = 'y ~
## x'
```

<img src="index_files/figure-html/unnamed-chunk-163-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Last, here is an example of combining `scale_*` and `theme_*` with previous commands to really get a plot looking sharp.


``` r
ggplot(data = solvents, aes(x = boiling_point, y = vapor_pressure)) + 
  geom_smooth(color = "#4daf4a") +
  scale_x_continuous(
    name = "Boiling Point", breaks = seq(0,200,25), limits = c(30,210)
  ) +
  scale_y_continuous(
    name = "Vapor Pressure", breaks = seq(0,600,50)
  ) +
  geom_point(color = "#377eb8", size = 4, alpha = 0.6) +
  theme_bw() +
  theme(
    axis.text = element_text(color = "black"),
    text = element_text(size = 16, color = "black")
  )
## `geom_smooth()` using method = 'loess' and formula = 'y ~
## x'
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-164-1.png" alt="Vapor pressure as a function of boiling point. A scatter plot with trendline showing the vapor pressure of thirty-two solvents (y-axis) as a function of their boiling points (x-axis). Each point represents the boiling point and vapor pressure of one solvent. Data are from the 'solvents' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-164)Vapor pressure as a function of boiling point. A scatter plot with trendline showing the vapor pressure of thirty-two solvents (y-axis) as a function of their boiling points (x-axis). Each point represents the boiling point and vapor pressure of one solvent. Data are from the 'solvents' dataset used in UMD CHEM5725.</p>
</div>

In some cases, the following diagram illustrates a useful way to think about the `ggplot()` / `geom_*()` / `scale_*()` / `theme_*()` situation. It shows how we use these things together to achieve a sharp-looking plot:

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/what_is_ggplot.jpeg" alt="" width="100%" style="display: block; margin: auto;" />

#### concept check {-}

Complete the plot with a built-in complete theme that strips away the gray background and gridlines (its name starts with `theme_`). Press Run.

<div class="webr-cell"><textarea class="webr-code">ggplot(solvents, aes(x = boiling_point, y = vapor_pressure)) +
  geom_point() +
  ____</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Themes control the non-data ink &mdash; axes, background, gridlines, fonts &mdash; not how the data itself is drawn. Drawing the data is the job of geoms and scales.">
<p class="scq">Self-check: the <code>theme()</code> family controls which part of a plot?</p>
<label><input type="radio"> which geometric shapes represent the data</label>
<label><input type="radio"> how variables map to the axes</label>
<label><input type="radio"> the non-data ink: background, gridlines, fonts</label>
</div>

<hr>

## subplots {-}

We can make subplots using the `plot_grid()` function from the `cowplot` package, which we load with `library(cowplot)`. Let's see:


``` r
library(cowplot)
plot1 <-  ggplot(
            filter(alaska_lake_data, element_type == "free")
          ) +
          geom_violin(aes(x = park, y = mg_per_L)) + theme_classic() +
          ggtitle("A")

plot2 <-  ggplot(
            filter(alaska_lake_data, element_type == "bound")
          ) +
          geom_violin(aes(x = park, y = mg_per_L)) + theme_classic() +
          ggtitle("B")

plot3 <-  ggplot(
            filter(alaska_lake_data, element == "C")
          ) +
          geom_violin(aes(x = park, y = mg_per_L)) + theme_classic() +
          coord_flip() + ggtitle("C")

plot_grid(plot_grid(plot1, plot2), plot3, ncol = 1)
```

<img src="index_files/figure-html/unnamed-chunk-166-1.png" alt="" width="100%" style="display: block; margin: auto;" />

#### concept check {-}

`plot_grid()` from `cowplot` arranges finished plots into one figure. Fill in the two blanks with the plot objects `p1` and `p2` so they sit side by side, then press Run.

<div class="webr-cell"><textarea class="webr-code">p1 <- ggplot(solvents, aes(x = category, y = boiling_point)) +
  geom_boxplot() + theme_classic()
p2 <- ggplot(solvents, aes(x = boiling_point, y = vapor_pressure)) +
  geom_point() + theme_classic()

plot_grid(____, ____)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="plot_grid() takes already-built ggplot objects as its arguments and lays them out together; it does not take a dataset or an aes() mapping.">
<p class="scq">Self-check: what do you pass to <code>plot_grid()</code>?</p>
<label><input type="radio"> a dataset and an aes() mapping</label>
<label><input type="radio"> two or more finished plot objects</label>
<label><input type="radio"> a single geom to add to a plot</label>
</div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/4_datavis_2.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/4_datavis_2_flowchart.png" alt="Choosing geoms and facets. This decision flowchart starts from the kind of variables on the x and y axes and ends at the geoms and facet commands taught in this chapter and the last. Yellow boxes are questions about the data or the plot and green boxes are recommended commands." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-167)Choosing geoms and facets. This decision flowchart starts from the kind of variables on the x and y axes and ends at the geoms and facet commands taught in this chapter and the last. Yellow boxes are questions about the data or the plot and green boxes are recommended commands.</p>
</div>

The kind of data being plotted can help you choose which geom to use: `geom_smooth()` with `geom_point()` for two continuous variables, and `geom_tile()` (a heat map) for two discrete variables and one continuous variable. When labeling which point is which matters, `geom_text_repel()` labels them without overlap. Facets split a plot into small multiples, one panel per level of a categorical variable. Every aesthetic mapping creates a scale that a `scale_*` command adjusts, themes control the non-data ink, and `plot_grid()` combines finished plots into one figure.

:::

| Function | What it is for | What we vary |
|---|---|---|
| `geom_smooth()` | a trend line through two continuous variables | `color` |
| `geom_tile()` | a heat map: two discrete variables and one continuous | `aes(fill = ...)`, border `color`, `linewidth` |
| `geom_text()`, `geom_text_repel()` | text at each point (the repel version nudges labels apart) | `aes(label = ...)` |
| `facet_grid()` | small multiples in a row, a column, or both | `. ~ var`, `var ~ .`, `var1 ~ var2` |
| `facet_wrap()` | small multiples when there are many panels | `var ~ .` |
| `scale_fill_gradient()` | the color gradient of a continuous fill | `low`, `high` |
| `scale_fill_brewer()` | RColorBrewer colors for a discrete fill | `palette` |
| `scale_x_continuous()`, `scale_y_continuous()` | axis title, tick marks and range | `name`, `breaks`, `limits` |
| `theme_classic()`, `theme_bw()`, `theme_dark()`, `theme_void()` | complete themes for the non-data ink | which one |
| `theme()` | individual non-data components | `text = element_text(size = ..., color = ...)`, `axis.text` |
| `plot_grid()` | arranges finished plot objects into one figure | the plot objects, `ncol` |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/data_vis2/hospital/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/data_vis2/hospital/cover.png" alt="Vital Signs cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/data_vis2/hospital/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Vital Signs</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Data Visualization II &middot; heatmaps, facets &amp; reading the plot</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">A hospital at the end of a long shift. Read a patient&rsquo;s metabolomics with heat maps and facets to find what is wrong before time runs out.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/data_vis2/airship/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/data_vis2/airship/cover.png" alt="The Alembic cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/data_vis2/airship/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Alembic</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Data Visualization II &middot; multiple mappings + solvent selection</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">A brass-and-canvas airship listing toward a crash, with an alien sickness under your skin. Work the solvent data through the test stations to mix a cure and escape.</div>
</div>
</div>
</div>

<hr>

<!-- Legacy pdf-report version of these exercises (kept dormant; the interactive rooms above are the live version). -->

<!-- ## exercises {-}

In this set of exercises we're going to practice making more plots using the dataset `solvents`. Well, you don't have to use `solvents`, you could use something else if you want, but `solvents` is a fun one to explore. Since you are now familiar with filtering and plotting data, the prompts in this assignment are going to be relatively open ended - I do not care what variables you map to x, y, fill, color, etc. Rather, I expect your submission to demonstrate to me that you have explored each of the new topics covered in the previous chapter. This includes geoms beyond `geom_point()` and `geom_violin()`, facets, scale modifications, and theme adjustments. Be creative! Explore the solvents dataset. Find something interesting! **Show me that you have mastered this material.** Don't forget about the ggplot cheat sheet (see the "Links" section in this book).

As before, for these exercises, you will write your code and answers to any questions in the Script Editor window of your RStudio as an R Markdown document. You will compile that file as a pdf and submit it on Canvas. If you have any questions please let me know.

Some pointers:

- If your code goes off the page, don't be afraid to wrap it across multiple lines, as shown in some of the examples in the previous set of exercises.

- Don't be afraid to put the variable with the long elements / long text on the y-axis and the continuous variable on the x-axis.

1. Create a plot that has x and y axes that are continuous variables. Add to this plot `facet_grid`, and specify that the facets should be based on a categorical variable (ideally a categorical variable with a small number of total categories). Now make two versions of that plot, one that uses the `scales = "free"` feature of `facet_grid` and a second the other does not (i.e. one should use `facet_grid(<things>)`, while the other uses `facet_grid(<things>, scales = "free")`). Write a single caption that describes *both* plots, highlighting the advantages provided by each plot over the other. For additional tips on writing captions, please see the "Writing" chapter in this book.

2. Using a continuous variable on one axis and a discrete (categorical) variable on the other, create two plots that are identical except that one uses `geom_point()`, while the other uses `geom_jitter()`. Write a single caption that describes *both* plots. The caption should highlight the differences between these two plots and it should describe case(s) in which you think it would be appropriate to use `geom_jitter()` over `geom_point()`.

3. Make a plot that has four aesthetic mappings (x and y mappings count). Use the `scales_*` family of commands to modify some aspect of each scale create by the four mappings. Hint: some scales are somewhat tricky to modify (alpha, linetype, ...), and some scales are easier to modify (x, y, color, fill, shape). You may need to use some google searches to help you. Queries along the lines of "how to modify point color in ggplot" should direct you to a useful resource.

4. Make a duplicate of the plot you created in the previous question and modify its theme.

5. Identify a relationship between two variables in the dataset. Create a plot that is optimized (see note) to highlight the features of this relationship. Write a short caption that describes the plot *and* the trend you've identified and highlighted. Note: I realize that the word "optimize" is not clearly defined here. That's ok! You are the judge of what is optimized and what is not. Use your caption to make a case for *why* your plot is optimized.

6. Watch [this video](https://www.youtube.com/watch?v=LFDbqw2xPbQ) on bar plots. Add a section to the end of the R Markdown document you made for Part 2 that describes the problem outlined in the video and one potential solution to the problem. -->

<hr>

## further reading {-}

- [ggplot2 geom cheat sheet](https://thebustalab.github.io/integrated_bioanalytics/images/ggplot2_geoms.pdf). A handy reference that maps common plot types to their corresponding geoms, useful for quickly identifying the right geom for a given visualization need.

- [ggplot2: Elegant Graphics for Data Analysis](https://ggplot2-book.org/). The official ggplot2 book by Hadley Wickham, covering the grammar of graphics and providing in-depth explanations of layers, scales, coordinates, and themes.

- [R Graph Gallery](https://r-graph-gallery.com/). A curated collection of R graphics with reproducible code, organized by chart type, making it easy to find inspiration and example code for attractive figures.

- [ColorBrewer2](https://colorbrewer2.org/). An interactive tool for selecting perceptually appropriate color schemes for maps and charts, with options filtered by colorblind safety, print friendliness, and data type (sequential, diverging, qualitative).

- [Top R Color Palettes](https://www.datanovia.com/en/blog/top-r-color-palettes-to-know-for-great-data-visualization/). An overview of popular R color palettes including colorblind-friendly options, sequential gradients, and qualitative scales, with example plots for each.

- [Friends Don't Let Friends Make Bad Graphs](https://github.com/cxli233/FriendsDontLetFriends). A GitHub repository cataloging common data visualization mistakes with visual examples and explanations of why each practice should be avoided.

- [Edward Tufte](https://www.edwardtufte.com/tufte/). The website of Edward Tufte, whose books on information design and data visualization remain foundational references for clear, high-density graphics.

- [Look at Data](https://socviz.co/lookatdata.html). An open online chapter from Kieran Healy's "Data Visualization: A Practical Introduction," covering principles of visual perception and how they apply to choosing effective chart types.

- [Information Is Beautiful Awards](https://www.informationisbeautifulawards.com/showcase?award=2019&type=awards). An annual showcase of outstanding data visualization and infographics from around the world, useful for finding inspiration and seeing the range of what's possible.

- [Data Viz Inspiration](https://www.dataviz-inspiration.com/). A curated gallery of data visualization examples from practitioners, organized by chart type and use case, for discovering new approaches and aesthetics.

- [MetBrewer](https://github.com/BlakeRMills/MetBrewer). An R package providing color palettes inspired by works in the Metropolitan Museum of Art, offering aesthetically refined options for both categorical and continuous data.

- [Paletteer](https://github.com/EmilHvitfeldt/paletteer). A comprehensive R package that aggregates hundreds of color palettes from across the R ecosystem into a single consistent interface.

<!-- end -->

<!-- start data visualization III -->

________________________________________________________________________________________________
________________________________________________________________________________________________
________________________________________________________________________________________________

# (PART) EXPLORATORY ANALYSIS



# wrangling and summaries {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/wrangling.png" alt="" width="100%" style="display: block; margin: auto;" />

Data wrangling uses the concept of single-purpose functions, chained together with the pipe, to view, subset, reshape between wide and long formats, summarize by group, order, and add calculated columns to a dataset. This analysis can be used to answer questions such as "What is the mean height of each tree species in this dataset?" or "Which samples have the highest measured concentration of this analyte?"

<hr>

Data wrangling refers to the process of organizing, cleaning up, and making a "raw" data set more ready for downstream analysis. It is a key piece of any data analysis process, because data rarely arrive in the shape an analysis needs. Plotting with ggplot calls for a long table with one observation per row, while the clustering and dimensional-reduction methods later in the book want a wide table with one row per sample. Many scientific questions, such as how tall each tree species in New York City grows on average, are also answered not by the raw data but by summaries computed group by group. The verbs in this chapter return throughout the rest of the book, from counting the connections of each node in a network to summarizing the members of each cluster, and grouping and summarizing is the core move in this chapter's escape rooms. Here we will look at a few different aspects of wrangling, starting with how to look at a data set, then subsetting, pivoting, and summarizing data. (Getting an *outside* data set into R in the first place is a setup step rather than a wrangling one, so it lives under "data import" in the installation appendix.)

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","tidyr","ggplot2","readr"], datasets: [{ name: "alaska_lake_data", url: "/phylochemistry/sample_data/alaska_lake_data.csv" }, { name: "fadb_sample", url: "/phylochemistry/sample_data/fadb_sample.csv" }], setup: "suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(readr)})" };
</script>

## viewing data {-}

Before a data set can be wrangled, it helps to be able to *see* it. `head()` shows the first six rows, which is enough to recall what the columns are called, but not enough to get a feel for what is actually in the table. For that, there is `view()`:

<div class="webr-cell"><textarea class="webr-code">view(alaska_lake_data)</textarea></div>

That opens the whole table as a scrollable grid. Each column shows its name with its **type** underneath (`chr` for text, `dbl` for numbers with decimals, `int` for whole numbers, `lgl` for TRUE/FALSE, `fct` for a factor). Knowing a column's type matters more than it might seem because it decides which operations will work on it, and a number that gets imported as `chr` is one of the most common reasons a calculation can fail.

In this book's webR sandbox, very large tables are capped at the first 1000 rows so the browser stays responsive. When that happens the caption says so, and more can be requested with `view(alaska_lake_data, n = 5000)`. In addition, `view()` is not limited to data sets that were loaded in advance. It will show anything, including a table just built:

<div class="webr-cell"><textarea class="webr-code">view(select(alaska_lake_data, lake, pH))</textarea></div>

That second use is the one to get into the habit of. Every wrangling step in this chapter produces a new table, and the quickest way to check that a step did what was intended is to look at the result rather than guess at it. Finally, please note that `view()` is provided by the sandboxes in this book (and by the escape rooms). In R and RStudio on a local machine, the equivalent is `View()`, with a capital V.

#### concept check {-}

Fill in the blank with the command that opens the whole table, rather than just the top of it. Press Run.

<div class="webr-cell"><textarea class="webr-code">____(alaska_lake_data)</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="head() shows only the first six rows. view() opens the entire table in a scrollable grid, with each column&rsquo;s type shown under its name.">
<p class="scq">Self-check: you have run <code>head(alaska_lake_data)</code> and want to see the rest of it. What does <code>view(alaska_lake_data)</code> give you that <code>head()</code> does not?</p>
<label><input type="radio"> Every row, in a scrollable table</label>
<label><input type="radio"> The mean of each column</label>
<label><input type="radio"> A plot of the data</label>
</div>

<hr>

## subsetting {-}

So far, we have always been passing whole data sets to ggplot to do our plotting. However, suppose we wanted to get at just certain portions of our dataset, say, specific columns, or specific rows? Here are a few ways to do that:


``` r
# To look at a single column (the third column)
head(alaska_lake_data[,3])
## # A tibble: 6 × 1
##   water_temp
##        <dbl>
## 1       6.46
## 2       6.46
## 3       6.46
## 4       6.46
## 5       6.46
## 6       6.46

# To look at select columns:
head(alaska_lake_data[,2:5])
## # A tibble: 6 × 4
##   park  water_temp    pH element
##   <chr>      <dbl> <dbl> <chr>  
## 1 BELA        6.46  7.69 C      
## 2 BELA        6.46  7.69 N      
## 3 BELA        6.46  7.69 P      
## 4 BELA        6.46  7.69 Cl     
## 5 BELA        6.46  7.69 S      
## 6 BELA        6.46  7.69 F

# To look at a single row (the second row)
head(alaska_lake_data[2,])
## # A tibble: 1 × 7
##   lake  park  water_temp    pH element mg_per_L element_type
##   <chr> <chr>      <dbl> <dbl> <chr>      <dbl> <chr>       
## 1 Devi… BELA        6.46  7.69 N          0.028 bound

# To look at select rows:
head(alaska_lake_data[2:5,])
## # A tibble: 4 × 7
##   lake  park  water_temp    pH element mg_per_L element_type
##   <chr> <chr>      <dbl> <dbl> <chr>      <dbl> <chr>       
## 1 Devi… BELA        6.46  7.69 N          0.028 bound       
## 2 Devi… BELA        6.46  7.69 P          0     bound       
## 3 Devi… BELA        6.46  7.69 Cl        10.4   free        
## 4 Devi… BELA        6.46  7.69 S          0.62  free

# To look at just a single column, by name
head(alaska_lake_data$pH)
## [1] 7.69 7.69 7.69 7.69 7.69 7.69

# To look at select columns by name
head(select(alaska_lake_data, park, water_temp))
## # A tibble: 6 × 2
##   park  water_temp
##   <chr>      <dbl>
## 1 BELA        6.46
## 2 BELA        6.46
## 3 BELA        6.46
## 4 BELA        6.46
## 5 BELA        6.46
## 6 BELA        6.46
```

#### concept check {-}

Fill in the blank with the verb that pulls out columns by name, so you get just `lake` and `pH`. Press Run.

<div class="webr-cell"><textarea class="webr-code">head(____(alaska_lake_data, lake, pH))</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="select() picks columns; filter() picks rows. The two are easy to mix up because both narrow the data, but they work along different dimensions of the table.">
<p class="scq">Self-check: which verb chooses <em>columns</em>?</p>
<label><input type="radio"> filter()</label>
<label><input type="radio"> select()</label>
<label><input type="radio"> arrange()</label>
</div>

<hr>

## wide and long data {-}

When we make data tables by hand, it's often easy to make a **wide-style table** like the following. In it, the abundances of 7 different fatty acids in 10 different species are tabulated. Each fatty acid gets its own row, each species, its own column.


``` r
head(fadb_sample)
## # A tibble: 6 × 11
##   fatty_acid      Agonandra_brasiliensis Agonandra_silvatica
##   <chr>                            <dbl>               <dbl>
## 1 Hexadecanoic a…                    3.4                 1  
## 2 Octadecanoic a…                    6.2                 0.1
## 3 Eicosanoic acid                    4.7                 3.5
## 4 Docosanoic acid                   77.4                 0.4
## 5 Tetracosanoic …                    1.4                 1  
## 6 Hexacosanoic a…                    1.9                12.6
## # ℹ 8 more variables: Agonandra_excelsa <dbl>,
## #   Heisteria_silvianii <dbl>, Malania_oleifera <dbl>,
## #   Ximenia_americana <dbl>, Ongokea_gore <dbl>,
## #   Comandra_pallida <dbl>, Buckleya_distichophylla <dbl>,
## #   Nuytsia_floribunda <dbl>
```

While this format is very nice for filling in by hand (such as in a lab notebook or similar), it does not groove with ggplot and other `tidyverse` functions very well. We need to convert it into a **long-style table**. This is done using `pivot_longer()`. This function can be thought of as transforming both the data's column names (or some of the column names) and the data matrix's values (in this case, the measurements) each into their own variables (i.e. columns). We can do this for our fatty acid dataset using the command below. In it, we specify what data we want to transform (`data = fadb_sample`), we need to tell it what columns we want to transform (`cols = 2:11`), what we want the new variable that contains column names to be called (`names_to = "plant_species"`) and what we want the new variable that contains matrix values to be called (`values_to = "relative_abundance"`). All together now:


``` r
pivot_longer(
  data = fadb_sample,
  cols = 2:11,
  names_to = "plant_species",
  values_to = "relative_abundance"
)
## # A tibble: 70 × 3
##    fatty_acid        plant_species        relative_abundance
##    <chr>             <chr>                             <dbl>
##  1 Hexadecanoic acid Agonandra_brasilien…                3.4
##  2 Hexadecanoic acid Agonandra_silvatica                 1  
##  3 Hexadecanoic acid Agonandra_excelsa                   1.2
##  4 Hexadecanoic acid Heisteria_silvianii                 2.9
##  5 Hexadecanoic acid Malania_oleifera                    0.7
##  6 Hexadecanoic acid Ximenia_americana                   3.3
##  7 Hexadecanoic acid Ongokea_gore                        1  
##  8 Hexadecanoic acid Comandra_pallida                    2.3
##  9 Hexadecanoic acid Buckleya_distichoph…                1.6
## 10 Hexadecanoic acid Nuytsia_floribunda                  3.8
## # ℹ 60 more rows
```

Brilliant! Now we have a long-style table that can be used with ggplot.

Occasionally we need to go the other way. Some functions (particularly the clustering and
dimensional-reduction ones we meet later in the book) want a **numeric matrix**: one row per sample,
one column per measured variable. That is a wide table again, and `pivot_wider()` is how we get back
to one. It is the exact inverse of `pivot_longer()`, and it takes the mirror-image arguments: instead
of saying which columns to gather up and what to *name* the two new variables, we say which existing
variable holds the names that should become column headers (`names_from`) and which one holds the
values that should fill the matrix (`values_from`).

Let's take the long table we just made and fold it back up. We'll save the long version first so we
have something to hand to `pivot_wider()`:


``` r
fadb_long <- pivot_longer(
  data = fadb_sample,
  cols = 2:11,
  names_to = "plant_species",
  values_to = "relative_abundance"
)

pivot_wider(
  data = fadb_long,
  names_from = "plant_species",
  values_from = "relative_abundance"
)
## # A tibble: 7 × 11
##   fatty_acid      Agonandra_brasiliensis Agonandra_silvatica
##   <chr>                            <dbl>               <dbl>
## 1 Hexadecanoic a…                    3.4                 1  
## 2 Octadecanoic a…                    6.2                 0.1
## 3 Eicosanoic acid                    4.7                 3.5
## 4 Docosanoic acid                   77.4                 0.4
## 5 Tetracosanoic …                    1.4                 1  
## 6 Hexacosanoic a…                    1.9                12.6
## 7 Octacosanoic a…                    5                  81.4
## # ℹ 8 more variables: Agonandra_excelsa <dbl>,
## #   Heisteria_silvianii <dbl>, Malania_oleifera <dbl>,
## #   Ximenia_americana <dbl>, Ongokea_gore <dbl>,
## #   Comandra_pallida <dbl>, Buckleya_distichophylla <dbl>,
## #   Nuytsia_floribunda <dbl>
```

That should look familiar. It is `fadb_sample` again. Any column *not* named in `names_from` or
`values_from` is left alone and used to identify the rows, which is why `fatty_acid` comes back as the
first column without our having to mention it.

#### concept check {-}

`fadb_sample` is wide: one column per plant species. Fill in the blank to name the new column that will hold those species names. Press Run.

<div class="webr-cell"><textarea class="webr-code">pivot_longer(
  data = fadb_sample,
  cols = 2:11,
  names_to = ____,
  values_to = "relative_abundance"
)</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Pivoting to long form turns the old column headers into the values of a new variable, and the numbers in the matrix into the values of another. Nothing is thrown away &mdash; the same information is just reshaped into the tidy form ggplot expects.">
<p class="scq">Self-check: when you pivot a table longer, what happens to the old column names?</p>
<label><input type="radio"> they become the values of a new variable</label>
<label><input type="radio"> they are deleted</label>
<label><input type="radio"> they become the row names</label>
</div>

<hr>

## the pipe (%>%) {-}

We have seen how to create new objects using `<-`, and we have been filtering and plotting data using, for example:


``` r
ggplot(filter(alaska_lake_data, park == "BELA"), aes(x = pH, y = lake)) + geom_col()
```

<img src="index_files/figure-html/unnamed-chunk-196-1.png" alt="" width="100%" style="display: block; margin: auto;" />

However, as our analyses get more complex, the code can get long and hard to read. We're going to use the pipe `%>%` to help us with this. Check it out:


``` r
alaska_lake_data %>%
  filter(park == "BELA") %>%
  ggplot(aes(x = pH, y = lake)) + geom_col()
```

<img src="index_files/figure-html/unnamed-chunk-197-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Neat! Another way to think about the pipe:

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/pipe.jpg" alt="" width="100%" style="display: block; margin: auto;" />

The pipe will become more important as our analyses become more sophisticated, which happens very quickly when we start working with summary statistics, as we shall now see...

#### concept check {-}

Fill in the blank with the pipe, so the data flows from one line to the next. Press Run.

<div class="webr-cell"><textarea class="webr-code">alaska_lake_data ____
  filter(park == "BELA") %>%
  ggplot(aes(x = pH, y = lake)) + geom_col()</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="The pipe hands whatever is on its left to the function on its right as that function&rsquo;s first argument. That is why the data set only has to be named once, at the top, instead of being nested inside every call.">
<p class="scq">Self-check: what does <code>x %>% f()</code> do?</p>
<label><input type="radio"> passes x to f() as its first argument</label>
<label><input type="radio"> assigns the result of f() into x</label>
<label><input type="radio"> runs f() before x</label>
</div>

<hr>

## summary statistics {-}

So far, we have been plotting raw data. This is well and good, but it is not always suitable. Often we have scientific questions that cannot be answered by looking at raw data alone, or sometimes there is too much raw data to plot. For this, we need summary statistics: things like averages, standard deviations, and so on. While these metrics can be computed in Excel, programming such can be time consuming, especially for group statistics. Consider the example below, which uses the `ny_trees` dataset. The NY Trees dataset contains information on nearly 400,000 trees in New York City (this is after considerable filtering and simplification):


``` r
ny_trees <- getDataset("ny_trees")
head(ny_trees)
## # A tibble: 6 × 14
##   tree_height tree_diameter address        tree_loc pit_type
##         <dbl>         <dbl> <chr>          <chr>    <chr>   
## 1        21.1             6 1139 57 STREET Front    Sidewal…
## 2        59.0             6 2220 BERGEN A… Across   Sidewal…
## 3        92.4            13 2254 BERGEN A… Across   Sidewal…
## 4        50.2            15 2332 BERGEN A… Across   Sidewal…
## 5        95.0            21 2361 EAST   7… Front    Sidewal…
## 6        67.5            19 2409 EAST   7… Front    Continu…
## # ℹ 9 more variables: soil_lvl <chr>, status <chr>,
## #   spc_latin <chr>, spc_common <chr>, trunk_dmg <chr>,
## #   zipcode <dbl>, boroname <chr>, latitude <dbl>,
## #   longitude <dbl>
```

Nearly 400,000 observations of 14 variables! That's more than 5M data points! Now, what is the average and standard deviation of the height and diameter of each tree species within each NY borough? Do those values change for trees that are in parks versus sidewalk pits?? It is hard to know how one would even begin to approach such questions using traditional spreadsheets. Here, we will answer these questions with ease using two new commands: `group_by()` and `summarize()`. Let's get to it.

Say that we want to know (and of course, visualize) the mean and standard deviation of the heights of each tree species in NYC. We can see that data in the first few columns of the NY trees dataset above, but how to calculate these statistics? In R, mean can be computed with `mean()` and standard deviation can be calculated with `sd()`. We will use the function `summarize()` to calculate summary statistics. So, we can calculate the average and standard deviation of all the trees in the data set as follows:


``` r
ny_trees %>%
  summarize(mean_height = mean(tree_height))
## # A tibble: 1 × 1
##   mean_height
##         <dbl>
## 1        72.6

ny_trees %>%
  summarize(stdev_height = sd(tree_height))
## # A tibble: 1 × 1
##   stdev_height
##          <dbl>
## 1         28.7
```

Great! But how to do this for each species? We need to subdivide the data by species, then compute the mean and standard deviation, then recombine the results into a new table. First, we use `group_by()`. Note that in ny_trees, species are indicated in the column called `spc_latin`. Once the data is grouped, we can use `summarize()` to compute statistics.


``` r
ny_trees %>%
  group_by(spc_latin) %>%
  summarize(mean_height = mean(tree_height))
## # A tibble: 12 × 2
##    spc_latin              mean_height
##    <chr>                        <dbl>
##  1 ACER PLATANOIDES              82.6
##  2 ACER RUBRUM                  106. 
##  3 ACER SACCHARINUM              65.6
##  4 FRAXINUS PENNSYLVANICA        60.6
##  5 GINKGO BILOBA                 90.4
##  6 GLEDITSIA TRIACANTHOS         53.0
##  7 PLATANUS ACERIFOLIA           82.0
##  8 PYRUS CALLERYANA              21.0
##  9 QUERCUS PALUSTRIS             65.5
## 10 QUERCUS RUBRA                111. 
## 11 TILIA CORDATA                 98.8
## 12 ZELKOVA SERRATA              101.
```

Bam. Mean height of each tree species. We can also count the number of observations using `n()`:


``` r
ny_trees %>%
  group_by(spc_latin) %>%
  summarize(number_of_individuals = n())
## # A tibble: 12 × 2
##    spc_latin              number_of_individuals
##    <chr>                                  <int>
##  1 ACER PLATANOIDES                       67260
##  2 ACER RUBRUM                            11506
##  3 ACER SACCHARINUM                       13161
##  4 FRAXINUS PENNSYLVANICA                 16987
##  5 GINKGO BILOBA                          15672
##  6 GLEDITSIA TRIACANTHOS                  48707
##  7 PLATANUS ACERIFOLIA                    80075
##  8 PYRUS CALLERYANA                       39125
##  9 QUERCUS PALUSTRIS                      37058
## 10 QUERCUS RUBRA                          10020
## 11 TILIA CORDATA                          25970
## 12 ZELKOVA SERRATA                        13221
```

Cool! `summarize()` is more powerful, though. We can do many summary statistics at once:


``` r
ny_trees %>%
  group_by(spc_latin) %>%
  summarize(
    mean_height = mean(tree_height),
    stdev_height = sd(tree_height)
  ) -> ny_trees_by_spc_summ
ny_trees_by_spc_summ
## # A tibble: 12 × 3
##    spc_latin              mean_height stdev_height
##    <chr>                        <dbl>        <dbl>
##  1 ACER PLATANOIDES              82.6        17.6 
##  2 ACER RUBRUM                  106.         15.7 
##  3 ACER SACCHARINUM              65.6        16.6 
##  4 FRAXINUS PENNSYLVANICA        60.6        21.3 
##  5 GINKGO BILOBA                 90.4        24.5 
##  6 GLEDITSIA TRIACANTHOS         53.0        13.0 
##  7 PLATANUS ACERIFOLIA           82.0        16.0 
##  8 PYRUS CALLERYANA              21.0         5.00
##  9 QUERCUS PALUSTRIS             65.5         6.48
## 10 QUERCUS RUBRA                111.         20.7 
## 11 TILIA CORDATA                 98.8        32.6 
## 12 ZELKOVA SERRATA              101.         10.7
```

Now we can use this data in plotting. For this, we will use a new geom, `geom_pointrange`, which takes `x` and `y` aesthetics, as usual, but also requires two additional y-ish aesthetics `ymin` and `ymax` (or `xmin` and `xmax` for variation along x). Also, note that in the aesthetic mappings for `xmin` and `xmax`, we can use a mathematical expression: `mean-stdev` and `mean+stdev`, respectively. In our case, these are `mean_height - stdev_height` and `mean_height + stdev_height`. Let's see it in action:


``` r
ny_trees_by_spc_summ %>%
ggplot() +
  geom_pointrange(
      aes(
        y = spc_latin,
        x = mean_height,
        xmin = mean_height - stdev_height,
        xmax = mean_height + stdev_height
      )
    )
```

<img src="index_files/figure-html/unnamed-chunk-204-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Cool! Just like that, we've found (and visualized) the average and standard deviation of tree heights, by species, in NYC. But it doesn't stop there. We can use `group_by()` and `summarize()` on multiple variables (i.e. more groups). We can do this to examine the properties of each tree species in each NYC borough. Let's check it out:


``` r
ny_trees %>%
  group_by(spc_latin, boroname) %>%
  summarize(
    mean_diam = mean(tree_diameter),
    stdev_diam = sd(tree_diameter)
  ) -> ny_trees_by_spc_boro_summ
ny_trees_by_spc_boro_summ
## # A tibble: 48 × 4
## # Groups:   spc_latin [12]
##    spc_latin        boroname  mean_diam stdev_diam
##    <chr>            <chr>         <dbl>      <dbl>
##  1 ACER PLATANOIDES Bronx         13.9        6.74
##  2 ACER PLATANOIDES Brooklyn      15.4       14.9 
##  3 ACER PLATANOIDES Manhattan     11.6        8.45
##  4 ACER PLATANOIDES Queens        15.1       12.9 
##  5 ACER RUBRUM      Bronx         11.4        7.88
##  6 ACER RUBRUM      Brooklyn      10.5        7.41
##  7 ACER RUBRUM      Manhattan      6.63       4.23
##  8 ACER RUBRUM      Queens        14.1        8.36
##  9 ACER SACCHARINUM Bronx         19.7       10.5 
## 10 ACER SACCHARINUM Brooklyn      22.2       10.1 
## # ℹ 38 more rows
```

Now we have summary statistics for each tree species within each borough. This is different from the previous plot in that we now have an additional variable (boroname) in our summarized dataset. This additional variable needs to be encoded in our plot. Let's map boroname to the y axis and facet over tree species, which used to be on the y axis. We'll also manually modify the theme element `strip.text.y` to get the species names in a readable position.


``` r
ny_trees_by_spc_boro_summ %>%
ggplot() +
  geom_pointrange(
    aes(
      y = boroname,
      x = mean_diam,
      xmin = mean_diam-stdev_diam,
      xmax = mean_diam+stdev_diam
    )
  ) +
  facet_grid(spc_latin~.) +
  theme(
    strip.text.y = element_text(angle = 0)
  )
```

<img src="index_files/figure-html/unnamed-chunk-206-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Excellent! And if we really want to go for something pretty:


``` r
ny_trees_by_spc_boro_summ %>%
ggplot() +
  geom_pointrange(
    aes(
      y = boroname,
      x = mean_diam,
      xmin = mean_diam-stdev_diam,
      xmax = mean_diam+stdev_diam,
      fill = spc_latin
    ), color = "black", shape = 21
  ) +
  labs(
    y = "Borough", 
    x = "Trunk diameter"
    # caption = str_wrap(
    #   "Figure 1: Diameters of trees in New York City. Points correspond to
    #   average diameters of each tree species in each borough. Horizontal lines
    #   indicate the standard deviation of tree diameters. Points are colored
    #   according to tree species.",
    #   width = 80
    # )
  ) +
  facet_grid(spc_latin~.) +
  guides(fill = "none") +
  scale_fill_brewer(palette = "Paired") +
  theme_bw() +
  theme(
    strip.text.y = element_text(angle = 0),
    plot.caption = element_text(hjust = 0.5)
  )
```

<img src="index_files/figure-html/unnamed-chunk-207-1.png" alt="" width="100%" style="display: block; margin: auto;" />

*Now* we are getting somewhere. It looks like there are some really big maple trees (Acer) in Queens.

#### concept check {-}

Fill in the blank so the mean pH is worked out separately for each park, rather than once across the whole data set. Press Run.

<div class="webr-cell"><textarea class="webr-code">alaska_lake_data %>%
  ____(park) %>%
  summarize(mean_pH = mean(pH))</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="group_by() splits the data into piles; summarize() then collapses each pile down to a single row. Without the group_by(), summarize() sees one big pile and returns one row for the whole data set.">
<p class="scq">Self-check: what does <code>summarize()</code> do to the number of rows?</p>
<label><input type="radio"> returns one row per group</label>
<label><input type="radio"> leaves the number of rows unchanged</label>
<label><input type="radio"> adds a row for every observation</label>
</div>

<hr>

## ordering {-}

We can also sort or order a data frame based on a specific column with the command `arrange()`. Let's have a quick look. Suppose we wanted to know which lake was the coldest:


``` r
arrange(alaska_lake_data, water_temp)
## # A tibble: 220 × 7
##    lake             park  water_temp    pH element mg_per_L
##    <chr>            <chr>      <dbl> <dbl> <chr>      <dbl>
##  1 Desperation_Lake NOAT        2.95  6.34 C          2.1  
##  2 Desperation_Lake NOAT        2.95  6.34 N          0.005
##  3 Desperation_Lake NOAT        2.95  6.34 P          0    
##  4 Desperation_Lake NOAT        2.95  6.34 Cl         0.2  
##  5 Desperation_Lake NOAT        2.95  6.34 S          2.73 
##  6 Desperation_Lake NOAT        2.95  6.34 F          0.01 
##  7 Desperation_Lake NOAT        2.95  6.34 Br         0    
##  8 Desperation_Lake NOAT        2.95  6.34 Na         1.11 
##  9 Desperation_Lake NOAT        2.95  6.34 K          0.16 
## 10 Desperation_Lake NOAT        2.95  6.34 Ca         5.87 
## # ℹ 210 more rows
## # ℹ 1 more variable: element_type <chr>
```

Or suppose we wanted to know which was the warmest?


``` r
arrange(alaska_lake_data, desc(water_temp))
## # A tibble: 220 × 7
##    lake      park  water_temp    pH element mg_per_L
##    <chr>     <chr>      <dbl> <dbl> <chr>      <dbl>
##  1 Lava_Lake BELA        20.2  7.42 C          8.3  
##  2 Lava_Lake BELA        20.2  7.42 N          0.017
##  3 Lava_Lake BELA        20.2  7.42 P          0.001
##  4 Lava_Lake BELA        20.2  7.42 Cl         2.53 
##  5 Lava_Lake BELA        20.2  7.42 S          0.59 
##  6 Lava_Lake BELA        20.2  7.42 F          0.04 
##  7 Lava_Lake BELA        20.2  7.42 Br         0.01 
##  8 Lava_Lake BELA        20.2  7.42 Na         2.93 
##  9 Lava_Lake BELA        20.2  7.42 K          0.57 
## 10 Lava_Lake BELA        20.2  7.42 Ca        11.8  
## # ℹ 210 more rows
## # ℹ 1 more variable: element_type <chr>
```

`arrange()` will work on grouped data, which is particularly useful in combination with `slice()`, which can show us the first n elements in each group:


``` r
alaska_lake_data %>%
  group_by(park) %>%
  arrange(water_temp) %>%
  slice(1)
## # A tibble: 3 × 7
## # Groups:   park [3]
##   lake  park  water_temp    pH element mg_per_L element_type
##   <chr> <chr>      <dbl> <dbl> <chr>      <dbl> <chr>       
## 1 Devi… BELA        6.46  7.69 C            3.4 bound       
## 2 Wild… GAAR        5.5   6.98 C            6.5 bound       
## 3 Desp… NOAT        2.95  6.34 C            2.1 bound
```

It looks like the coldest lakes in the three parks are Devil Mountain Lake, Wild Lake, and Desperation Lake!

#### concept check {-}

Fill in the blank so the lakes come out warmest first. Press Run.

<div class="webr-cell"><textarea class="webr-code">arrange(alaska_lake_data, ____(water_temp))</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="arrange() sorts ascending by default, so the smallest value lands on top. Wrapping the column in desc() flips it, which is how you ask for the largest instead.">
<p class="scq">Self-check: on its own, <code>arrange()</code> sorts in which order?</p>
<label><input type="radio"> descending</label>
<label><input type="radio"> ascending</label>
<label><input type="radio"> the order the rows were already in</label>
</div>

<hr>

## mutate {-}

One last thing before our exercises... there is another command called `mutate()`. It is like summarize in that it calculates user-defined statistics, but it creates output on a per-observation level instead of for each group. This means that it doesn't make the data set smaller. In fact, it makes it bigger, by creating a new column for each new variable defined inside `mutate()`. It can also take grouped data. This is really useful for calculating percentages within groups. For example: within each park, what percent of the park's total dissolved sulfur does each lake have?


``` r
alaska_lake_data %>%
  filter(element == "S") %>%
  group_by(park) %>%
  select(lake, park, element, mg_per_L) %>%
  mutate(percent_S = mg_per_L/sum(mg_per_L)*100)
## # A tibble: 20 × 5
## # Groups:   park [3]
##    lake                park  element mg_per_L percent_S
##    <chr>               <chr> <chr>      <dbl>     <dbl>
##  1 Devil_Mountain_Lake BELA  S           0.62     32.3 
##  2 Imuruk_Lake         BELA  S           0.2      10.4 
##  3 Kuzitrin_Lake       BELA  S           0.29     15.1 
##  4 Lava_Lake           BELA  S           0.59     30.7 
##  5 North_Killeak_Lake  BELA  S           0.04      2.08
##  6 White_Fish_Lake     BELA  S           0.18      9.38
##  7 Iniakuk_Lake        GAAR  S          12.1      13.2 
##  8 Kurupa_Lake         GAAR  S          12.4      13.6 
##  9 Lake_Matcharak      GAAR  S          13.3      14.5 
## 10 Lake_Selby          GAAR  S           7.92      8.64
## 11 Nutavukti_Lake      GAAR  S           2.72      2.97
## 12 Summit_Lake         GAAR  S           3.21      3.50
## 13 Takahula_Lake       GAAR  S           5.53      6.03
## 14 Walker_Lake         GAAR  S           5.77      6.30
## 15 Wild_Lake           GAAR  S          28.7      31.3 
## 16 Desperation_Lake    NOAT  S           2.73     25.8 
## 17 Feniak_Lake         NOAT  S           4.93     46.5 
## 18 Lake_Kangilipak     NOAT  S           0.55      5.19
## 19 Lake_Narvakrak      NOAT  S           1.38     13.0 
## 20 Okoklik_Lake        NOAT  S           1.01      9.53
```

The percent columns for each park add to 100%, so, for example, Devil Mountain Lake has 32.3% of BELA's dissolved sulfur.

#### concept check {-}

Fill in the blank with the verb that adds a new column without collapsing the rows. Press Run.

<div class="webr-cell"><textarea class="webr-code">alaska_lake_data %>%
  filter(element == "S") %>%
  group_by(park) %>%
  select(lake, park, element, mg_per_L) %>%
  ____(percent_S = mg_per_L/sum(mg_per_L)*100)</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Both verbs can do the same arithmetic on grouped data; the difference is what comes back. summarize() collapses each group to one row, while mutate() keeps every observation and glues the answer on as a new column &mdash; which is what you want for a within-group percentage.">
<p class="scq">Self-check: how does <code>mutate()</code> differ from <code>summarize()</code>?</p>
<label><input type="radio"> mutate() keeps one row per observation; summarize() returns one row per group</label>
<label><input type="radio"> mutate() returns one row per group; summarize() keeps every row</label>
<label><input type="radio"> they are the same; mutate() is just the newer name</label>
</div>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/6_wrangling_summaries.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/6_wrangling_summaries_flowchart.png" alt="Choosing a wrangling verb. This decision flowchart starts from what a table should look like after a wrangling step and ends at the verb that produces it. Yellow boxes are questions about the desired result and green boxes are the verbs from this chapter that enact that action." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-212)Choosing a wrangling verb. This decision flowchart starts from what a table should look like after a wrangling step and ends at the verb that produces it. Yellow boxes are questions about the desired result and green boxes are the verbs from this chapter that enact that action.</p>
</div>

Wrangling comes down to deciding what the table should look like after each step. Pivoting changes the shape without changing the data: long tables suit ggplot, and wide tables with one row per sample suit the matrix analyses later in the book. `group_by()` with `summarize()` collapses each group to a single row, while `mutate()` keeps every row and adds a column. The pipe (`%>%`) chains these steps together, and `view()` on the result is the quickest way to check that each step did what was intended.

:::

| Function | What it does | What to set |
|---|---|---|
| `view()` | opens a whole table as a scrollable grid, with each column's type | the table, plus `n = 5000` to see past the first 1000 rows (`View()` in RStudio) |
| `select()` | keeps only the named columns | the column names |
| `filter()` | keeps only the rows that meet a condition | the condition, such as `park == "BELA"` |
| `pivot_longer()` | wide to long: column names and values each become a new column | `cols`, `names_to`, `values_to` |
| `pivot_wider()` | long to wide, the exact inverse of `pivot_longer()` | `names_from`, `values_from` |
| `%>%` | passes the result on the left to the function on the right as its first argument | |
| `group_by()` + `summarize()` | one row per group, holding the statistics asked for | the grouping columns, with `mean()`, `sd()`, `n()` inside `summarize()` |
| `arrange()` | sorts rows, smallest first | the column, wrapped in `desc()` for largest first |
| `slice()` | keeps the first n rows (of each group, after `group_by()`) | n, as in `slice(1)` |
| `mutate()` | adds a new column and keeps every row, and works within groups after `group_by()` | the new column, as in `percent_S = mg_per_L/sum(mg_per_L)*100` |
| `geom_pointrange()` | plots a summary point with a range around it | `x` and `y`, plus `ymin` and `ymax` (or `xmin` and `xmax`) |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/wrangling/trees/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/wrangling/trees/cover.png" alt="The Collector&rsquo;s Vault cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/wrangling/trees/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Collector&rsquo;s Vault</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Wrangling &amp; Summaries &middot; group_by + summarize</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">A forest ecologist on an alien world, and a hoarder of curiosities. Each monorail car is sorted by a different variable &mdash; group and summarize the census to work out which one opens the vault.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/wrangling/egypt/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/wrangling/egypt/cover.png" alt="The Manifest cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/wrangling/egypt/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Manifest</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Wrangling &amp; Summaries &middot; group_by + summarize</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">You come into Alexandria on a wine ship, and the harbor will not release it until the manifest is reconciled. Group and tally the cargo, dock to market to library, before the tide turns.</div>
</div>
</div>
</div>

<hr>

<!-- Legacy pdf-report version of these exercises (kept dormant; the interactive rooms above are the live version). -->

<!-- ## exercises {-}

Isn’t seven the most powerfully magical number? *Isn’t seven the most powerfully magical number?*  Yes... I think the idea of a seven-part assignment would greatly appeal to an alchemist.

In this set of exercises we are going to use the periodic table. After you run `library(phylochemistry)` you can load that data set using `periodic_table`. Please use that dataset to run analyses and answer the following questions/prompts. Compile the answers in an R Markdown document, compile it as a pdf, and upload it to the Canvas assignment. Please let me know if you have any questions. Good luck, and have fun!

Some pointers:

- If your code goes off the page, please wrap it across multiple lines, as shown in some of the examples in the previous set of exercises.

- Don't be afraid to put the variable with the long elements / long text on the y-axis and the continuous variable on the x-axis.

- If your axis tick labels are overlapping or not visible, do something to fix that. Some solutions could be: move the legend to the top of the plot (`theme(legend.position = "top")`), rotate the text (`theme(axis.text.x = element_text(angle = 90)`), or make the text smaller (`theme(axis.text.x = element_text(size = 8)`).

1. Make a plot using `geom_point()` that shows the average atomic weight of the elements discovered in each year spanned by the dataset (i.e. what was the average weight of the elements discovered in 1900? 1901? 1902? etc.). You should see a trend, particularly after 1950. What do you think has caused this trend?



2. The column `state_at_RT` indicates the state of each element at room temperate. Make a plot that shows the average first ionization potential of all the elements belonging to each state group indicated in `state_at_RT` (i.e. what is the average 1st ionization potential of all elements that are solid at room temp? liquid? etc.). Which is the highest?



3. Filter the dataset so that only elements with atomic number less than 85 are included. Considering only these elements, what is the average and standard deviation of boiling points for each type of `crystal_structure`? Make a plot using `geom_pointrange()` that shows the mean and standard deviation of each of these groups. What's up with elements that have a cubic crystal structure?



4. Now filter the original dataset so that only elements with atomic number less than 37 are considered. The elements in this dataset belong to the first four periods. What is the average abundance of each of these four *periods* in seawater? i.e. what is the average abundance of all elements from period 1? period 2? etc. Which period is the most abundant? In this context what does "CHON" mean? (not the rock band, though they are also excellent, especially that song that features GoYama)



5. Now filter the original dataset so that only elements with atomic number less than 103 are considered. Filter it further so that elements from group number 18 are excluded. Using this twice-filtered dataset, compute the average, minimum, and maximum values for electronegativiy for each `group_number`. Use `geom_point()` and `geom_errorbar()` to illustrate the average, minimum, and maximum values for each group number.



6. Filter the dataset so that only elements with atomic number less than 85 are considered. Group these by `color`. Now filter out those that have `color == "colorless"`. Of the remaining elements, which has the widest range of specific heats? Use `geom_point()` and `geom_errorbar()` to illustrate the mean and standard deviation of each color's specific heats.



7. You have learned many things in this course so far. `read_csv()`, `filter()`, `ggplot()`, and now `group_by()`, `summarize()`, `mutate()`, `arrange()`, and `slice()`. Using **all** these commands, create one or more graphics to illustrate what you consider to be one or more interesting trends in a data set of your own choosing. Use theme elements and scales to enhance your plot. Give your plot a nice caption based on the caption guide in this book. -->

<hr>

## further reading {-}

- [Tidy Data Tutor](https://tidydatatutor.com/vis.html). This interactive site animates what happens to a data frame as verbs like `select()`, `filter()`, or `pivot_longer()` are applied, making it easier to see how each operation reshapes the tables.

- [tidyverse cheat sheet](https://posit.co/resources/cheatsheets/#r-programming). Posit maintains printable cheat sheets for dplyr, tidyr, and readr that summarize the verbs we used here; they’re handy for looking up a forgotten argument name or exploring related functions.

- [tidyr and dplyr vignettes](https://tidyr.tidyverse.org/articles/tidy-data.html). The official package articles dig into the philosophy behind tidy data, the rationale for pivoting functions, and worked examples that go deeper than our walkthrough.

- [R for Data Science, Chapter 5–10](https://r4ds.hadley.nz/transform). Hadley Wickham and Mine Çetinkaya-Rundel’s open textbook expands on wrangling, reshaping, and summarizing with narratives, exercises, and datasets that reinforce the patterns we practiced.

- [genzplyr](https://github.com/hadley/genzplyr). genzplyr is an alternative syntax for dplyr that replaces boring old function names with GenZ slang. Data wrangling is about to hit different.


# distances and scaling {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/dist_matrix.jpg" alt="" width="100%" style="display: block; margin: auto;" />

Distance analysis uses the concept of a distance metric (Euclidean, Manhattan, correlation, cosine, or a metric suited to abundance, presence and absence, or mixed data) to convert a table of samples and variables into a distance matrix holding one value for every pair of samples, with scaling determining how much each variable contributes to those values. This analysis can be used to answer questions such as "Under the chosen metric, which sample in this reference set is closest to the unknown?" or "Does scaling the variables change which pairs of samples are closest?"

<hr>

Many of the analyses in the rest of this book start from one question: which samples are alike? A similarity network joins samples that are alike, hierarchical clustering merges them into a tree, k-means and dbscan sort them into groups, ordination methods such as MDS place them near one another on a plot, and matching an unknown GC-MS spectrum or retrieving a related protein from a library means finding the entry most like a query. Every one of those methods runs on a **distance matrix**: a table holding one number for every pair of samples that says how different the two are. This chapter is about building that matrix well, which comes down to two decisions that are easy to make by accident. **Scaling decides which variables count. The distance metric decides what "similar" means.** Neither choice has a single right answer, but both change the result, so both should be made on purpose.

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","tidyr","ggplot2","readr"], datasets: [{ name: "alaska_lake_data", url: "/phylochemistry/sample_data/alaska_lake_data.csv" }, { name: "wood_smoke", url: "/phylochemistry/sample_data/wood_smoke_data.csv" }, { name: "hops_components", url: "/phylochemistry/sample_data/hops_components.csv" }], setup: "suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(readr)}); alaska_lake_data_wide <- alaska_lake_data %>% select(-element_type) %>% pivot_wider(names_from = 'element', values_from = 'mg_per_L'); wood_smoke_wide <- wood_smoke %>% select(wood_type, species, compound, abundance_mg_g) %>% pivot_wider(names_from = 'compound', values_from = 'abundance_mg_g')" };
</script>

## distance matrices {-}

A distance matrix compares every sample with every other sample across all of the measured variables at once, and boils each comparison down to a single number, as in the illustration at the top of this chapter. Small numbers mean similar samples.

First, we need our data set in wide format, with one row per sample and one column per variable:


``` r
alaska_lake_data %>%
    select(-element_type) %>%
    pivot_wider(names_from = "element", values_from = "mg_per_L") -> alaska_lake_data_wide
head(alaska_lake_data_wide)
## # A tibble: 6 × 15
##   lake       park  water_temp    pH     C     N     P     Cl
##   <chr>      <chr>      <dbl> <dbl> <dbl> <dbl> <dbl>  <dbl>
## 1 Devil_Mou… BELA        6.46  7.69   3.4 0.028 0      10.4 
## 2 Imuruk_La… BELA       17.4   6.44   4.7 0.013 0       1.18
## 3 Kuzitrin_… BELA        8.06  7.45   2   0     0       0.67
## 4 Lava_Lake  BELA       20.2   7.42   8.3 0.017 0.001   2.53
## 5 North_Kil… BELA       11.3   8.04   4.3 0.037 0.001 337.  
## 6 White_Fis… BELA       12.0   7.82  12.3 0.034 0.006 105.  
## # ℹ 7 more variables: S <dbl>, F <dbl>, Br <dbl>, Na <dbl>,
## #   K <dbl>, Ca <dbl>, Mg <dbl>
```

Now we can compute a distance matrix. Here is the traditional way, using base R:


``` r
dist(alaska_lake_data_wide[,3:15])
##             1          2          3          4          5
## 2   17.249885                                            
## 3   13.914769   9.825572                                 
## 4   18.650639  12.114748  17.376585                      
## 5  363.367406 375.484304 376.096169 372.814170           
## 6  107.196874 119.469450 120.216457 116.204115 257.046356
## 7   39.939919  43.719116  42.365857  34.754470 375.000861
## 8   19.404912  21.984690  20.063580  18.697259 373.762458
## 9   35.533288  39.789532  38.784007  30.645412 372.279208
## 10  18.962699  14.634495  15.666485  10.483673 375.971844
## 11  18.453129  11.246167  14.445096   6.035171 375.825483
## 12  15.859597   8.463470   6.549584  14.247034 408.973609
## 13  53.990906  57.852872  56.692667  47.946077 375.976344
## 14  27.647239  27.763703  27.745856  19.099653 375.370523
## 15  53.952032  58.544454  57.044065  50.265090 375.483212
## 16  13.653806  15.851229   7.656391  19.617519 375.983281
## 17  14.509806  16.700167  10.740051  19.120889 375.673721
## 18  13.153727  13.931840   8.987793  15.893494 375.157921
## 19  18.520826  10.826147  14.818691   4.351309 375.348981
## 20  13.122339  13.918487   9.649135  14.221515 374.915449
##             6          7          8          9         10
## 2                                                        
## 3                                                        
## 4                                                        
## 5                                                        
## 6                                                        
## 7  121.114036                                            
## 8  117.766213  26.564153                                 
## 9  117.707763   7.201256  22.418984                      
## 10 119.608791  30.092744  10.637359  26.116748           
## 11 119.365204  33.019096  15.336409  29.255482   5.952777
## 12 130.491702  41.856664  17.229544  37.778483  11.140371
## 13 125.047466  18.551858  43.715031  22.853050  45.370561
## 14 119.711970  17.822205  17.140450  15.116676  15.261002
## 15 124.815436  19.456110  38.576517  21.589961  44.248959
## 16 120.008119  37.645002  16.021790  34.347377  15.155177
## 17 119.635012  35.256225  12.522921  32.181857  13.699739
## 18 118.629445  37.805337  17.533849  34.070348  14.570844
## 19 118.831349  33.976175  16.986590  30.206181   7.697126
## 20 118.308513  35.461496  15.850232  31.733081  12.479645
##            11         12         13         14         15
## 2                                                        
## 3                                                        
## 4                                                        
## 5                                                        
## 6                                                        
## 7                                                        
## 8                                                        
## 9                                                        
## 10                                                       
## 11                                                       
## 12  10.180989                                            
## 13  46.940423  57.993866                                 
## 14  16.757819  25.552154  30.739429                      
## 15  48.524147  57.622278  27.204181  35.158036           
## 16  16.018137   9.916751  52.513357  25.306954  51.656812
## 17  15.475985  10.697363  51.133725  23.902339  48.735302
## 18  14.167245  10.455806  52.153491  25.115004  52.172107
## 19   2.178394  11.082962  47.508028  17.698579  49.659940
## 20  12.209922   9.846948  49.759392  22.485011  50.153277
##            16         17         18         19
## 2                                             
## 3                                             
## 4                                             
## 5                                             
## 6                                             
## 7                                             
## 8                                             
## 9                                             
## 10                                            
## 11                                            
## 12                                            
## 13                                            
## 14                                            
## 15                                            
## 16                                            
## 17   5.535921                                 
## 18   7.313364   9.643066                      
## 19  16.910716  16.591947  14.272415           
## 20   7.593005   9.322022   2.664249  12.413960
```

We can also get distances directly from `runMatrixAnalysis()`, this course's matrix-analysis function, by specifying `analysis = "dist"`. The argument `output_format = "long"` asks for the distances as a **long table**, one row per pair of lakes, rather than as the compact triangle `dist()` printed above. The long shape is the one we usually want, because it can be filtered, sorted and plotted like any other tidy table, and because it is exactly the shape a network's edge list needs.


``` r
alaska_dist_long <- runMatrixAnalysis(
    data = alaska_lake_data_wide,
    analysis = c("dist"),
    output_format = "long",
    scale_variance = FALSE,
    columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
    columns_w_sample_ID_info = c("lake", "park")
)
## Replacing NAs in your data with mean

head(alaska_dist_long)
## # A tibble: 6 × 7
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 Devil_Mountain_Lake_BELA  Imuruk_Lake_BELA            17.2
## 2 Devil_Mountain_Lake_BELA  Kuzitrin_Lake_BELA          13.9
## 3 Devil_Mountain_Lake_BELA  Lava_Lake_BELA              18.7
## 4 Devil_Mountain_Lake_BELA  North_Killeak_Lake_BELA    363. 
## 5 Devil_Mountain_Lake_BELA  White_Fish_Lake_BELA       107. 
## 6 Devil_Mountain_Lake_BELA  Iniakuk_Lake_GAAR           39.9
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
## # ℹ 4 more variables: lake_sample_1 <chr>,
## #   park_sample_1 <chr>, lake_sample_2 <chr>,
## #   park_sample_2 <chr>
```

Because the long table is tidy, finding the samples most like a given sample is just a filter and a sort. These are the lakes closest to Lake Narvakrak:


``` r
alaska_dist_long %>%
  filter(sample_unique_ID_sample_1 == "Lake_Narvakrak_NOAT") %>%
  arrange(distance) %>%
  head(3)
## # A tibble: 3 × 7
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 Lake_Narvakrak_NOAT       Nutavukti_Lake_GAAR         2.18
## 2 Lake_Narvakrak_NOAT       Lava_Lake_BELA              4.35
## 3 Lake_Narvakrak_NOAT       Lake_Selby_GAAR             7.70
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
## # ℹ 4 more variables: lake_sample_1 <chr>,
## #   park_sample_1 <chr>, lake_sample_2 <chr>,
## #   park_sample_2 <chr>
```

Let's look at all the distances at once. Why is North Killeak Lake so distant from everyone? Wasn't that lake the one with such high chloride?


``` r
plot1 <- ggplot(
  alaska_dist_long,
  aes(x = sample_unique_ID_sample_1, y = sample_unique_ID_sample_2, fill = distance)
) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
plot1
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-256-1.png" alt="Pairwise distances between Alaskan lakes, computed on unscaled data. A heat map in which each tile is one pair of lakes, with lake names on both axes and fill color showing the euclidean distance between that pair across all thirteen measured variables. Light tiles indicate dissimilar pairs. Because the variables were not scaled before the distances were computed, the pattern is dominated by the single most abundant analyte. Data are the 'alaska_lake_data' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-256)Pairwise distances between Alaskan lakes, computed on unscaled data. A heat map in which each tile is one pair of lakes, with lake names on both axes and fill color showing the euclidean distance between that pair across all thirteen measured variables. Light tiles indicate dissimilar pairs. Because the variables were not scaled before the distances were computed, the pattern is dominated by the single most abundant analyte. Data are the 'alaska_lake_data' dataset used in UMD CHEM5725.</p>
</div>

#### concept check {-}

Fill in the blank so that the distances come back as one row per pair of lakes. Press Run.

<div class="webr-cell"><textarea class="webr-code">runMatrixAnalysis(
    data = alaska_lake_data_wide,
    analysis = "dist",
    output_format = "____",
    scale_variance = FALSE,
    columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
    columns_w_sample_ID_info = "lake"
) %>% head()</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="A distance matrix holds one number per PAIR of samples. Twenty lakes give 20 x 19 = 380 ordered pairs, and the long format lists each one as a row, so it can be filtered, sorted and plotted like any other table.">
<p class="scq">Self-check: in the long format, what does one row represent?</p>
<label><input type="radio"> One lake</label>
<label><input type="radio"> One measured variable</label>
<label><input type="radio"> One pair of lakes</label>
</div>

<hr>

## scaling {-}

Back to North Killeak Lake. Let's look at the averages and spreads of each analyte, and then at chloride specifically:


``` r
alaska_lake_data %>%
  group_by(element) %>%
  summarize(
    mean_mg_per_L = mean(mg_per_L),
    sd_mg_per_L = sd(mg_per_L)
  )
## # A tibble: 11 × 3
##    element mean_mg_per_L sd_mg_per_L
##    <chr>           <dbl>       <dbl>
##  1 Br            NA         NA      
##  2 C              4.66       2.84   
##  3 Ca            18.2       16.4    
##  4 Cl            23.1       77.5    
##  5 F             NA         NA      
##  6 K              1.01       1.87   
##  7 Mg             7.12       8.62   
##  8 N              0.0382     0.0567 
##  9 Na            12.6       37.1    
## 10 P              0.0006     0.00135
## 11 S              5.21       7.03
```


``` r
alaska_lake_data %>% filter(element == "Cl") %>%
  ggplot(aes(x = mg_per_L, y = lake)) + geom_col()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-258-1.png" alt="Chloride abundance across Alaskan lakes. A bar chart showing the concentration of chloride (in mg per L, x-axis) in each of twenty Alaskan lakes (lake names on y-axis). Each bar is a single measurement of chloride in a single lake. North Killeak Lake stands out, and because chloride is measured in much larger numbers than the other analytes, this one lake and this one analyte dominate the unscaled distances above. Data are from the 'alaska_lake_data' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-258)Chloride abundance across Alaskan lakes. A bar chart showing the concentration of chloride (in mg per L, x-axis) in each of twenty Alaskan lakes (lake names on y-axis). Each bar is a single measurement of chloride in a single lake. North Killeak Lake stands out, and because chloride is measured in much larger numbers than the other analytes, this one lake and this one analyte dominate the unscaled distances above. Data are from the 'alaska_lake_data' dataset used in UMD CHEM5725.</p>
</div>

Chloride is far more abundant than all the other elements, and North Killeak Lake has very high chloride. This means that the distances we computed above are essentially controlled by chloride, not by all elements equally. What if we want equal control? The fix is to **scale** each variable before computing distances: subtract the column's mean and divide by its standard deviation. Every column then has a mean of 0 and a standard deviation of 1 (these are sometimes called z-scores), so a difference of one standard deviation counts the same whether it is in chloride, phosphorus, pH or water temperature. Base R's `scale()` does it like this:


``` r
alaska_scaled <- scale(alaska_lake_data_wide[,3:15])
head(round(alaska_scaled, 2))
##      water_temp    pH     C     N     P    Cl     S     F
## [1,]      -0.87  1.32 -0.44 -0.18 -0.44 -0.16 -0.65  0.80
## [2,]       1.29 -1.41  0.02 -0.44 -0.44 -0.28 -0.71  0.06
## [3,]      -0.55  0.79 -0.93 -0.67 -0.44 -0.29 -0.70 -0.31
## [4,]       1.85  0.73  1.28 -0.37  0.30 -0.27 -0.66  0.80
## [5,]       0.10  2.08 -0.12 -0.02  0.30  4.05 -0.74  3.38
## [6,]       0.24  1.60  2.69 -0.07  3.99  1.06 -0.72  1.16
##         Br    Na     K    Ca    Mg
## [1,] -0.22 -0.10  0.10 -0.76 -0.36
## [2,] -0.30 -0.30 -0.37 -1.05 -0.73
## [3,] -0.30 -0.31 -0.44 -1.00 -0.80
## [4,] -0.26 -0.26 -0.24 -0.39 -0.50
## [5,]  3.94  4.03  3.90  0.71  3.55
## [6,]  1.00  1.12  1.32  0.03  1.05
```

`runMatrixAnalysis()` scales for us with `scale_variance = TRUE`, which is its default. Importantly, scaling is a choice, not a requirement. If every column is in the same units and the large values genuinely matter more, then leaving the data unscaled is a defensible choice. Some distance metrics, which we will meet below, also need the raw values and must not be scaled at all. But whenever the columns are measurements in different units, scale first.


``` r
library(cowplot)
runMatrixAnalysis(
    data = alaska_lake_data_wide,
    analysis = c("dist"),
    output_format = "long",
    scale_variance = TRUE,
    columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
    columns_w_sample_ID_info = c("lake", "park")
) %>% ggplot(
  aes(x = sample_unique_ID_sample_1, y = sample_unique_ID_sample_2, fill = distance)
) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) -> plot2
## Replacing NAs in your data with mean

plot_grid(plot1, plot2, ncol = 1, labels = c("A", "B"))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-260-1.png" alt="The effect of scaling on a distance matrix. Two heat maps of the same twenty Alaskan lakes, with lake names on both axes and fill color showing the distance between each pair. A) Distances computed on the raw measurements, which are controlled almost entirely by chloride because chloride is reported in far larger numbers than the other analytes. B) Distances computed after every variable was centered and scaled to unit variance, so that a one-standard-deviation difference counts the same in every analyte. Data are from the 'alaska_lake_data' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-260)The effect of scaling on a distance matrix. Two heat maps of the same twenty Alaskan lakes, with lake names on both axes and fill color showing the distance between each pair. A) Distances computed on the raw measurements, which are controlled almost entirely by chloride because chloride is reported in far larger numbers than the other analytes. B) Distances computed after every variable was centered and scaled to unit variance, so that a one-standard-deviation difference counts the same in every analyte. Data are from the 'alaska_lake_data' dataset used in UMD CHEM5725.</p>
</div>

#### concept check {-}

Fill in the blank with the command that centers each column and divides it by its standard deviation. Press Run.

<div class="webr-cell"><textarea class="webr-code">round(head(____(alaska_lake_data_wide[,3:15])), 2)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Scaling puts every analyte on the same footing, so a one-standard-deviation difference counts the same in chloride as it does in phosphorus. Without it, the analyte reported in the largest numbers controls the distances almost on its own.">
<p class="scq">Self-check: why does scaling change which lakes come out looking similar?</p>
<label><input type="radio"> Because it removes outlying lakes from the data set</label>
<label><input type="radio"> Because it puts every analyte on the same footing, so no single large-valued analyte can dominate the distance</label>
<label><input type="radio"> Because it converts distances into similarities</label>
</div>

<hr>

## distance metrics {-}

Everything so far has used **euclidean distance**, the straight-line distance between two points, extended to as many dimensions as there are variables. It is the default nearly everywhere, and for measurements in different units, once they are scaled, it is usually a sensible choice. But it carries assumptions: that every variable is a continuous number, that an absolute difference means the same thing anywhere on the scale, and that a value of zero is nothing special. When the data break those assumptions, euclidean distance can give a confident and wrong answer about which samples are alike. `runMatrixAnalysis()` offers several other metrics through its `distance_method` argument. Each one is a different definition of "similar", and the sections below pair each with the kind of data it suits.

### euclidean and manhattan {-}

Euclidean distance squares each difference before adding them up (and then takes the square root of the total). **Manhattan distance**, also called city-block distance, simply adds up the absolute differences. The name comes from walking a city grid: the distance between two corners is the blocks walked east plus the blocks walked north, not the straight line through the buildings.

The squaring matters. Consider two pairs of samples. In the first pair, the samples differ by 1 unit in each of four variables. In the second, they differ by 4 units in one variable and not at all in the other three:


``` r
small_spread <- c(1, 1, 1, 1)
one_big      <- c(4, 0, 0, 0)

tibble(
  pair      = c("small_spread", "one_big"),
  euclidean = c(sqrt(sum(small_spread^2)), sqrt(sum(one_big^2))),
  manhattan = c(sum(abs(small_spread)),     sum(abs(one_big)))
)
## # A tibble: 2 × 3
##   pair         euclidean manhattan
##   <chr>            <dbl>     <dbl>
## 1 small_spread         2         4
## 2 one_big              4         4
```

Manhattan distance calls the two pairs equally different, since the total difference is 4 in both. Euclidean distance calls the second pair twice as far apart, because squaring rewards a single large difference over several small ones. Neither is wrong. But when one extreme value in one variable (a contaminated sample, an instrument spike) should not be allowed to decide which samples are alike, Manhattan distance is the more forgiving choice. It is requested with `distance_method = "manhattan"`, and it should be scaled for the same reasons euclidean distance is.

#### concept check {-}

Fill in the blank to compute the Manhattan distance between these two samples. Press Run.

<div class="webr-cell"><textarea class="webr-code">sample_a <- c(2, 5, 1, 7)
sample_b <- c(3, 5, 4, 6)

sqrt(sum((sample_a - sample_b)^2))   # euclidean
sum(____(sample_a - sample_b))       # manhattan</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Euclidean distance squares each difference before summing, so one large difference grows much faster than several small ones. Manhattan distance adds the absolute differences, so a difference of 4 in one variable counts exactly as much as differences of 1 in four variables.">
<p class="scq">Self-check: which metric is pulled harder by a single very large difference in one variable?</p>
<label><input type="radio"> Euclidean, because it squares each difference</label>
<label><input type="radio"> Manhattan, because it adds up absolute differences</label>
<label><input type="radio"> Neither; the two always rank pairs of samples the same way</label>
</div>

<hr>

### correlation and cosine {-}

Sometimes two samples have the same pattern across the variables but at different overall sizes. A diluted extract and a concentrated one, a small leaf and a large one, a long burn and a short one: the profile is the same, but every number in one sample is larger. Euclidean and Manhattan distances treat that size difference as dissimilarity. If the question is about the *pattern*, we want a metric that ignores size.

**Correlation distance** is 1 minus the Pearson correlation between two samples across all the variables (`distance_method = "correlation"`). Two samples whose values rise and fall together have a correlation near 1 and so a distance near 0, however different their totals are. **Cosine distance** (`distance_method = "cosine"`) treats each sample as an arrow pointing out from the origin and measures the angle between two arrows: arrows pointing the same way are at distance 0 no matter how long they are. The two are close cousins. The difference is that correlation first subtracts each sample's own mean, while cosine does not. Cosine is the standard choice for comparing the embeddings we will meet in the language model chapters, where each sample is described by hundreds of numbers and the direction of the arrow carries the meaning.

The `wood_smoke` data set holds the abundances of 254 compounds in smoke from six tree species, three hardwoods and three softwoods. The species produce different total amounts of smoke compounds:


``` r
wood_smoke %>%
  group_by(wood_type, species) %>%
  summarize(total_mg_g = sum(abundance_mg_g), .groups = "drop") %>%
  arrange(total_mg_g)
## # A tibble: 6 × 3
##   wood_type species            total_mg_g
##   <chr>     <chr>                   <dbl>
## 1 softwood  eastern_white_pine       209.
## 2 hardwood  red_maple                240.
## 3 softwood  eastern_hemlock          293.
## 4 hardwood  paper_birch              346.
## 5 softwood  balsam_fir               379.
## 6 hardwood  northern_red_oak         424.
```

Let's ask which species is most like red maple, first by euclidean distance and then by correlation distance:


``` r
wood_smoke %>%
  select(wood_type, species, compound, abundance_mg_g) %>%
  pivot_wider(names_from = "compound", values_from = "abundance_mg_g") -> wood_smoke_wide

closest_to_red_maple <- function(method) {
  runMatrixAnalysis(
    data = wood_smoke_wide,
    analysis = "dist",
    distance_method = method,
    scale_variance = FALSE,
    output_format = "long",
    columns_w_values_for_single_analyte = colnames(wood_smoke_wide)[-(1:2)],
    columns_w_sample_ID_info = c("species", "wood_type")
  ) %>%
    filter(sample_unique_ID_sample_1 == "red_maple_hardwood") %>%
    arrange(distance) %>%
    head(2)
}

closest_to_red_maple("euclidean")
## # A tibble: 2 × 7
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 red_maple_hardwood        eastern_hemlock_softwo…     56.4
## 2 red_maple_hardwood        paper_birch_hardwood        61.6
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
## # ℹ 4 more variables: species_sample_1 <chr>,
## #   wood_type_sample_1 <chr>, species_sample_2 <chr>,
## #   wood_type_sample_2 <chr>
closest_to_red_maple("correlation")
## # A tibble: 2 × 7
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 red_maple_hardwood        northern_red_oak_hardw…   0.0177
## 2 red_maple_hardwood        eastern_hemlock_softwo…   0.125 
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
## # ℹ 4 more variables: species_sample_1 <chr>,
## #   wood_type_sample_1 <chr>, species_sample_2 <chr>,
## #   wood_type_sample_2 <chr>
```

By euclidean distance, red maple's nearest neighbor is eastern hemlock, a softwood whose main similarity to red maple is that it produces a similar total amount of smoke compounds. By correlation distance, the nearest neighbor is northern red oak, a fellow hardwood with a similar profile at a different overall level. Here, scaling is off on purpose: every column is in the same units (mg of compound per g of wood), and z-scaling each compound would let the hundreds of trace compounds count as much as the major ones.

#### concept check {-}

Fill in the blank with the metric that compares the pattern of compounds rather than the amounts, and see which species comes out closest to paper birch. Press Run.

<div class="webr-cell"><textarea class="webr-code">runMatrixAnalysis(
    data = wood_smoke_wide,
    analysis = "dist",
    distance_method = "____",
    scale_variance = FALSE,
    output_format = "long",
    columns_w_values_for_single_analyte = colnames(wood_smoke_wide)[-(1:2)],
    columns_w_sample_ID_info = c("species", "wood_type")
) %>%
  filter(sample_unique_ID_sample_1 == "paper_birch_hardwood") %>%
  arrange(distance)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Correlation distance compares how the values rise and fall across the variables. If every value in one sample is exactly twice the matching value in another, the correlation is 1 and the distance is 0, even though the euclidean distance between them could be large.">
<p class="scq">Self-check: sample B is exactly sample A with every value doubled. What is the correlation distance between them?</p>
<label><input type="radio"> Large, because every value differs</label>
<label><input type="radio"> Zero, because the pattern across the variables is identical</label>
<label><input type="radio"> Exactly 2, because the values were doubled</label>
</div>

<hr>

### abundance and composition data {-}

A great deal of chemical and biological data records **how much of each component** a sample contains: compound abundances from GC-MS, percentages of each compound class in a wax, counts of each species in a sample. Two things make this kind of data awkward for euclidean distance.

The first is zeros. In abundance data, a zero usually means "not present", and many samples share many zeros. Euclidean distance can produce a strange result here, sometimes called the abundance paradox. Consider three sites and three species:


``` r
paradox <- tibble(
  site      = c("site_1", "site_2", "site_3"),
  species_A = c(0, 1, 0),
  species_B = c(1, 0, 4),
  species_C = c(1, 0, 4)
)
paradox
## # A tibble: 3 × 4
##   site   species_A species_B species_C
##   <chr>      <dbl>     <dbl>     <dbl>
## 1 site_1         0         1         1
## 2 site_2         1         0         0
## 3 site_3         0         4         4
```

Sites 1 and 3 contain exactly the same species. Site 3 just has more of each. Site 2 shares no species at all with site 1. Yet euclidean distance says site 1 is closer to site 2:


``` r
runMatrixAnalysis(
    data = paradox,
    analysis = "dist",
    distance_method = "euclidean",
    scale_variance = FALSE,
    output_format = "long",
    columns_w_values_for_single_analyte = c("species_A", "species_B", "species_C"),
    columns_w_sample_ID_info = "site"
) %>% filter(sample_unique_ID_sample_1 == "site_1")
## # A tibble: 2 × 3
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 site_1                    site_2                      1.73
## 2 site_1                    site_3                      4.24
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
```

**Bray-Curtis dissimilarity** (`distance_method = "bray_curtis"`) was built for this kind of data. It adds up the absolute differences between two samples and divides by the total amount in both, so it runs from 0 (identical) to 1 (nothing in common). A component absent from both samples adds nothing to either part of that fraction, so shared absences never make two samples look alike. On the same three sites, it puts site 1 with site 3, where it belongs:


``` r
runMatrixAnalysis(
    data = paradox,
    analysis = "dist",
    distance_method = "bray_curtis",
    scale_variance = FALSE,
    output_format = "long",
    columns_w_values_for_single_analyte = c("species_A", "species_B", "species_C"),
    columns_w_sample_ID_info = "site"
) %>% filter(sample_unique_ID_sample_1 == "site_1")
## # A tibble: 2 × 3
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 site_1                    site_2                       1  
## 2 site_1                    site_3                       0.6
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
```

When each sample's values are percentages that add up to 100, Bray-Curtis has a particularly plain reading: it is the fraction of the composition that the two samples do **not** have in common. The `chemical_blooms` data set records the percentage of each compound class in the leaf waxes of 78 plant species, and nearly three quarters of its entries are zero. Let's compare two members of the mint family, *Monarda fistulosa* and *Salvia apiana*, with a stonecrop, *Crassula perfoliata*:


``` r
mint_comparison <- chemical_blooms %>%
  filter(label %in% c("Monarda_fistulosa", "Salvia_apiana", "Crassula_perfoliata"))
mint_comparison
## # A tibble: 3 × 10
##   label     Alkanes Sec_Alcohols Others Fatty_acids Alcohols
##   <chr>       <dbl>        <dbl>  <dbl>       <dbl>    <dbl>
## 1 Monarda_…    0               0      0        12.5     37.6
## 2 Salvia_a…    0               0      0        16.4     10.7
## 3 Crassula…    9.81            0      0        22.8     30.9
## # ℹ 4 more variables: Triterpenoids <dbl>, Ketones <dbl>,
## #   Other_compounds <dbl>, Aldehydes <dbl>

compare_waxes <- function(method) {
  runMatrixAnalysis(
    data = mint_comparison,
    analysis = "dist",
    distance_method = method,
    scale_variance = FALSE,
    output_format = "long",
    columns_w_values_for_single_analyte = colnames(chemical_blooms)[-1],
    columns_w_sample_ID_info = "label"
  ) %>% filter(sample_unique_ID_sample_1 == "Monarda_fistulosa")
}

compare_waxes("euclidean")
## # A tibble: 2 × 3
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 Monarda_fistulosa         Salvia_apiana               40.6
## 2 Monarda_fistulosa         Crassula_perfoliata         39.9
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
compare_waxes("bray_curtis")
## # A tibble: 2 × 3
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 Monarda_fistulosa         Salvia_apiana              0.334
## 2 Monarda_fistulosa         Crassula_perfoliata        0.404
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
```

Euclidean distance calls *Monarda* very slightly closer to the stonecrop than to the other mint, largely because the two mints differ by about 30 percentage points in triterpenoids, and squaring makes that one large difference count heavily. Bray-Curtis puts the two mints together: they share about two thirds of their wax composition, whereas *Monarda* and the stonecrop share about 60%.

The second awkward feature is that percentages are not independent. If one component goes up, the others must go down, because the total is fixed at 100. Data with this property are called **compositional**, and the principled way to compare them is the **Aitchison distance** (`distance_method = "aitchison"`). It replaces each value with the logarithm of its ratio to the sample's geometric mean, then takes the euclidean distance between the results. Working with ratios means a component going from 1% to 2% counts as much as one going from 20% to 40%: both doubled. And it means two samples in the same proportions are identical, whatever their totals. The catch is that the logarithm of zero is undefined. `runMatrixAnalysis()` replaces zeros with half the smallest positive value and says so, but in data as zero-heavy as `chemical_blooms` those stand-in values end up driving the result. Aitchison distance is the right tool for compositions in which most components are present in most samples (the major fatty acids of a set of seed oils, for example). For zero-heavy composition data, Bray-Curtis is the safer choice.

**None of these three metrics can be used on scaled data.** Bray-Curtis, Aitchison and the Jaccard distance below all need the raw, non-negative values, and scaling centers every column on zero, which produces negative numbers. `runMatrixAnalysis()` stops with a message if they are combined with scaling, so each of them needs `scale_variance = FALSE`.

#### concept check {-}

Fill in the two blanks so that the paradox sites are compared with Bray-Curtis dissimilarity. Press Run, then try changing the second blank to `TRUE` to see what happens.

<div class="webr-cell"><textarea class="webr-code">paradox <- tibble(
  site      = c("site_1", "site_2", "site_3"),
  species_A = c(0, 1, 0),
  species_B = c(1, 0, 4),
  species_C = c(1, 0, 4)
)

runMatrixAnalysis(
    data = paradox,
    analysis = "dist",
    distance_method = "____",
    scale_variance = ____,
    output_format = "long",
    columns_w_values_for_single_analyte = c("species_A", "species_B", "species_C"),
    columns_w_sample_ID_info = "site"
)</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Bray-Curtis compares amounts of components and needs them as they were measured. Scaling centers each column on zero, which creates negative values that have no meaning as an amount, so runMatrixAnalysis refuses the combination.">
<p class="scq">Self-check: why must scaling be turned off for Bray-Curtis?</p>
<label><input type="radio"> Because it needs the raw, non-negative amounts, and scaling creates negative values</label>
<label><input type="radio"> Because Bray-Curtis already divides every column by its standard deviation</label>
<label><input type="radio"> Because scaling would make every distance exactly zero</label>
</div>

<hr>

### presence and absence {-}

Sometimes the amounts are not trustworthy or not interesting, and the only question is whether each thing is there: which compounds were detected, which genes are present in a genome, which species were seen at a site. For this, the **Jaccard distance** (`distance_method = "jaccard"`) treats every value above zero as "present", then compares the two sets: it is the number of things present in only one of the two samples, divided by the number present in either. Things absent from both are ignored, just as in Bray-Curtis. Here is the Jaccard distance between every pair of wood smoke samples:


``` r
runMatrixAnalysis(
    data = wood_smoke_wide,
    analysis = "dist",
    distance_method = "jaccard",
    scale_variance = FALSE,
    columns_w_values_for_single_analyte = colnames(wood_smoke_wide)[-(1:2)],
    columns_w_sample_ID_info = "species"
)
##                    red_maple northern_red_oak paper_birch
## northern_red_oak   0.4230769                             
## paper_birch        0.3902439        0.2602041            
## eastern_white_pine 0.5177665        0.3956522   0.3679245
## eastern_hemlock    0.5226131        0.3584071   0.4394619
## balsam_fir         0.5023923        0.2969432   0.3616071
##                    eastern_white_pine eastern_hemlock
## northern_red_oak                                     
## paper_birch                                          
## eastern_white_pine                                   
## eastern_hemlock             0.2009569                
## balsam_fir                  0.2286996       0.2117117
```

The three softwoods are all within about 0.23 of one another: on which compounds their smoke contains at all, they are nearly interchangeable, and each of them is further from every hardwood than from the other two softwoods. Note that this is the default `"wide"` output format, a triangle like the one `dist()` printed at the start of the chapter.

#### concept check {-}

Fill in the blank to compare the wood smoke samples on which compounds are present, ignoring how much of each there is. Press Run.

<div class="webr-cell"><textarea class="webr-code">runMatrixAnalysis(
    data = wood_smoke_wide,
    analysis = "dist",
    distance_method = "____",
    scale_variance = FALSE,
    columns_w_values_for_single_analyte = colnames(wood_smoke_wide)[-(1:2)],
    columns_w_sample_ID_info = "species"
)</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Jaccard turns every value into present or absent before comparing, so a compound at 0.1 mg/g counts exactly as much as one at 50 mg/g. That is the point when detection is all that can be trusted, and a loss of information when the amounts matter.">
<p class="scq">Self-check: two smoke samples contain exactly the same compounds, but every compound is ten times more abundant in one of them. What is their Jaccard distance?</p>
<label><input type="radio"> 10</label>
<label><input type="radio"> 0.9</label>
<label><input type="radio"> 0</label>
</div>

<hr>

### mixed data types {-}

Every metric so far needs numbers. Real data sets often mix numbers with categories: a habitat, a country of origin, a growth form, a yes or no. **Gower distance** (`distance_method = "gower"`) handles the mixture. For each variable it computes a difference between 0 and 1: for a number, the absolute difference divided by that variable's range, and for a category, 0 if the two samples match and 1 if they do not. The Gower distance is the average of those differences. Because each numeric variable is divided by its own range, Gower distance does its own scaling, so `runMatrixAnalysis()` leaves `scale_variance` out of it.

The `hops_components` data set describes 38 hop varieties by their oil and acid chemistry and by two categories: country of origin and brewing use (aroma, bittering or dry hopping). Let's find the varieties closest to Chinook, first on chemistry alone and then on chemistry plus the two categories:


``` r
hop_chemistry <- c(
  "total_oil", "alpha_acids", "beta_acids", "humulene",
  "myrcene", "humulone", "caryophyllene", "farnesene"
)

closest_to_chinook <- function(columns) {
  runMatrixAnalysis(
    data = hops_components,
    analysis = "dist",
    distance_method = "gower",
    output_format = "long",
    columns_w_values_for_single_analyte = columns,
    columns_w_sample_ID_info = "hop_variety"
  ) %>%
    filter(sample_unique_ID_sample_1 == "Chinook") %>%
    arrange(distance) %>%
    head(3)
}

closest_to_chinook(hop_chemistry)
## # A tibble: 3 × 3
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 Chinook                   Nugget                    0.0950
## 2 Chinook                   Millennium                0.104 
## 3 Chinook                   Herkules                  0.116 
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
closest_to_chinook(c("hop_origin", "hop_brewing_usage", hop_chemistry))
## # A tibble: 3 × 3
##   sample_unique_ID_sample_1 sample_unique_ID_samp…¹ distance
##   <chr>                     <chr>                      <dbl>
## 1 Chinook                   Centennial                 0.118
## 2 Chinook                   Nugget                     0.176
## 3 Chinook                   Millennium                 0.183
## # ℹ abbreviated name: ¹​sample_unique_ID_sample_2
```

On chemistry alone, Chinook's nearest neighbor is Nugget. Once origin and brewing use count, it is Centennial, which like Chinook is an American variety used for dry hopping. Whether the categories *should* count is a decision about the question being asked, not something the metric can settle.

#### concept check {-}

Fill in the blank with the metric that can compare hop varieties on a mix of numbers and categories. Press Run.

<div class="webr-cell"><textarea class="webr-code">runMatrixAnalysis(
    data = hops_components,
    analysis = "dist",
    distance_method = "____",
    output_format = "long",
    columns_w_values_for_single_analyte = c("hop_origin", "hop_brewing_usage", "alpha_acids", "beta_acids", "myrcene"),
    columns_w_sample_ID_info = "hop_variety"
) %>%
  filter(sample_unique_ID_sample_1 == "Saaz") %>%
  arrange(distance) %>%
  head(3)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Gower scores each variable separately on a 0 to 1 scale (a range-scaled difference for numbers, match or mismatch for categories) and averages them. Euclidean and Manhattan distances need every column to be a number, so they cannot use a column like country of origin at all.">
<p class="scq">Self-check: how does Gower distance score a categorical variable such as country of origin?</p>
<label><input type="radio"> By converting each country to a number and subtracting</label>
<label><input type="radio"> 0 if the two samples match and 1 if they differ</label>
<label><input type="radio"> It ignores categorical variables</label>
</div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/6b_distances_and_scaling.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/distance_flowchart.png" alt="Choosing a distance metric. This decision flowchart starts from what is in the columns of a data set and ends at a recommended setting for the distance_method argument of runMatrixAnalysis, together with the matching scale_variance setting. Yellow boxes are questions about the data and green boxes are recommended metrics." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-270)Choosing a distance metric. This decision flowchart starts from what is in the columns of a data set and ends at a recommended setting for the distance_method argument of runMatrixAnalysis, together with the matching scale_variance setting. Yellow boxes are questions about the data and green boxes are recommended metrics.</p>
</div>

Two decisions go into every distance matrix. **Scaling decides which variables count**: scale measurements that are in different units so that no single variable dominates, and leave raw amounts unscaled when you want distances to reflect potential differences in the scales that your variables occupy. **The distance metric decides what "similar" means**: the same size and values, the same pattern, the same composition, the same things present, or the same mix of measurements and categories. The flowchart and the table below summarize the choices.

:::

| `distance_method` | Similar means... | Typical data | Scale first? |
|---|---|---|---|
| `"euclidean"` | close values in every variable, with large single differences counting heavily | measurements in different units (pH, mg/L, temperature) | yes, when units differ |
| `"manhattan"` | close values in every variable, with one extreme difference counting less | as euclidean, when outliers or spikes are a concern | yes, when units differ |
| `"correlation"` | the same pattern across the variables, regardless of size | profiles at different concentrations or totals | optional |
| `"cosine"` | pointing in the same direction, regardless of length | embeddings and other high-dimensional data | optional |
| `"bray_curtis"` | sharing the same amounts of the same components | abundances and percentages, especially with many zeros | no |
| `"aitchison"` | the same proportions between components | compositions summing to 100% with few zeros | no |
| `"jaccard"` | containing the same things, amounts ignored | presence/absence, detected or not | no |
| `"gower"` | matching across a mix of numbers and categories | tables with categorical columns | handled internally |

<!-- ## exercises {-}

Escape-room cards go here once this chapter has rooms.

-->

<hr>

## further reading {-}

- [Legendre and Gallagher (2001), Ecologically meaningful transformations for ordination of species data](https://doi.org/10.1007/s004420100716). The classic account of why euclidean distance misbehaves on abundance data (the abundance paradox above is their kind of example), and of which distances and transformations avoid the problem.

- [Gower (1971), A general coefficient of similarity and some of its properties](https://doi.org/10.2307/2528823). The original description of the Gower coefficient for data sets that mix numeric and categorical variables.

- [Greenacre (2021), Compositional data analysis](https://doi.org/10.1146/annurev-statistics-042720-124436). A readable review of why percentages and other parts-of-a-whole data need log-ratio methods such as the Aitchison distance, including a frank discussion of what to do about zeros.

- [Aggarwal, Hinneburg and Keim (2001), On the surprising behavior of distance metrics in high dimensional space](https://doi.org/10.1007/3-540-44503-X_27). Shows how distances lose contrast as the number of variables grows, which is part of why direction-based measures such as cosine are favored for embeddings.

<!-- end -->


# networks {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/network.JPG" alt="" width="100%" style="display: block; margin: auto;" />

Network analysis uses the concept of nodes connected by edges to represent a dataset as entities and the relationships among them, either as a similarity network, in which edges join samples whose similarity exceeds a chosen threshold, or as an interaction network, in which edges are observed connections. Applying wrangling and summary techniques to network data can then examine edge direction, per-node summaries such as the number of connections, and the effect of removing nodes. This analysis can be used to answer questions such as "Which genes have expression profiles correlated above the chosen threshold across these samples?", "Which node has the most connections?", or "Which node, when removed, divides the network into the largest number of disconnected components?"

<hr>

A network is an interesting display because it can show both properties of an entity and also relationships between entities. A network does this using nodes, usually points, and edges, usually lines that connect the nodes. Networks answer questions about connections: which samples resemble which, which genes rise and fall together, which proteins bind one another, and which single node holds a whole system together. In research they appear as gene co-expression networks and protein-protein interaction networks, and in this course they build directly on the distance matrices of the previous chapter, distances and scaling, and on the `group_by()` and `summarize()` verbs from the wrangling chapter. Typically, nodes are things and edges are connections between them, which mirrors the underlying data structure. However, there are two distinct sources of such a structure:

- A **similarity network** is a structure we build. We start with a data matrix (samples for which we have measured many variables) and compute how similar every sample is to every other, then draw an edge wherever two samples are similar enough (see the bit about thresholds, below). Here, an edge means "these two samples resemble each other", and we decide how much resemblance is required for two samples to be connected, usually by setting that threshold.

- An **interaction network** is a structure we are given. Here the data are already a list of connections that were observed in the world: journeys taken, messages sent, proteins that bind, and so forth. An edge means "this thing did something to, or with, this other thing". There is no threshold to choose, because the edges are the observations.

That distinction is worth fixing firmly in mind now, because two networks built from these two different sources can look identical on the page but mean opposite things. A gene co-expression network is a *similarity* network: an edge says that the expression levels of two genes rise and fall together across the samples measured, which is something computed rather than observed. A protein-protein interaction network is an *interaction* network: an edge says that two proteins were observed to bind. These two distinct sorts of networks are easy to confuse, since both are drawn as dots and lines and both are about the molecules of the cell. But a well-connected gene in the first is simply a gene whose expression profile is unremarkable, while a well-connected protein in the second may be the most important molecule in the system.

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","tidyr","ggplot2","readr"], datasets: [{ name: "alaska_lake_data", url: "/phylochemistry/sample_data/alaska_lake_data.csv" }, { name: "passenger_flows", url: "/phylochemistry/sample_data/passenger_flows.csv" }, { name: "us_airports", url: "/phylochemistry/sample_data/us_airports.csv" }], setup: "suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(readr)})" };
</script>

## similarity networks {-}

A similarity network starts from a distance matrix, which is the subject of the previous chapter, distances and scaling. Here we use the Alaska lakes again, in wide format, with every analyte scaled and euclidean distance as the metric. Any of the other metrics from that chapter could be swapped in through `distance_method`, and the network would then join lakes that are similar in that other sense.


``` r
alaska_lake_data %>%
    select(-element_type) %>%
    pivot_wider(names_from = "element", values_from = "mg_per_L") -> alaska_lake_data_wide
```

Once we have a distance matrix (scaled or unscaled), we can build networks. However, networks are built from an **edge list**: a table that lists one row per connection in the network. So, we need to turn the distances into rows of `from`, `to`, and `weight`. Fortunately, our long-style distance matrix makes this easy. There is just one trick: **distance and similarity are the opposite of one another.** A *small* distance means two samples are *alike*. But an edge weight is drawn thick when it is *large*. Feeding raw distance in as the edge weight draws the most **dissimilar** pairs as the most strongly connected: rarely what is intended. That is what `similarity = 1 / (1 + distance) * 100` is for: it inverts distance into similarity. Whenever a network is built from distances, it is worth stopping to check which direction the metric runs in.

The similarity function above has a few parts that are perhaps not immediately obvious. Think about it like this: distance ranges, conceivably, from 0 to infinity. We would like similarity values derived from those distances that range from 0 to 100 (0% similar to 100% similar). If a distance is zero (100% similarity), then in our formula we get (1/(1+0)*100) = 100. If distance is really large, say, 10000, then the similarity is small (1/(1+10000)*100) = 0.01% similar. Minor notes: (i) adding the +1 means a distance of zero (identical items) is allowed, and (ii) if the distances are all very large or very small relative to 1, a scale factor can be added: 1 / (1 + d/k), where k is a "typical" distance to be mapped to 50%.


``` r
runMatrixAnalysis(
    data = alaska_lake_data_wide,
    analysis = c("dist"),
    output_format = "long",
    scale_variance = TRUE,
    columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
    columns_w_sample_ID_info = c("lake", "park")
) -> alaska_dist_long
## Replacing NAs in your data with mean

alaska_edges <- alaska_dist_long %>% 
  filter(distance > 0) %>%
  mutate(similarity = 1 / (1 + distance) * 100) %>%
  select(lake_sample_1, lake_sample_2, similarity)
alaska_edges
## # A tibble: 380 × 3
##    lake_sample_1       lake_sample_2      similarity
##    <chr>               <chr>                   <dbl>
##  1 Devil_Mountain_Lake Imuruk_Lake             21.4 
##  2 Devil_Mountain_Lake Kuzitrin_Lake           37.5 
##  3 Devil_Mountain_Lake Lava_Lake               22.7 
##  4 Devil_Mountain_Lake North_Killeak_Lake       9.34
##  5 Devil_Mountain_Lake White_Fish_Lake         13.7 
##  6 Devil_Mountain_Lake Iniakuk_Lake            19.5 
##  7 Devil_Mountain_Lake Kurupa_Lake             25.4 
##  8 Devil_Mountain_Lake Lake_Matcharak          21.5 
##  9 Devil_Mountain_Lake Lake_Selby              23.7 
## 10 Devil_Mountain_Lake Nutavukti_Lake          22.5 
## # ℹ 370 more rows
```

With the edgelist in hand, we can build a network easily with `buildNetwork()`:


``` r
net <- buildNetwork(
  edgelist = alaska_edges,
  node_attributes = select(alaska_lake_data_wide, lake, park)
)
## buildNetwork: every repeated node pair (A->B and B->A) had matching edge attributes, so the network is treated as undirected and 380 edges were collapsed to 190. Set directed = TRUE to keep both directions.
head(net$nodes)
##                               x          y
## Devil_Mountain_Lake 0.002877161 0.56904137
## Imuruk_Lake         0.130905007 0.72817176
## Kuzitrin_Lake       0.190748893 0.08256005
## Lava_Lake           0.731742195 0.58673776
## North_Killeak_Lake  1.000000000 0.00000000
## White_Fish_Lake     0.992161005 0.67375977
##                               node_name park
## Devil_Mountain_Lake Devil_Mountain_Lake BELA
## Imuruk_Lake                 Imuruk_Lake BELA
## Kuzitrin_Lake             Kuzitrin_Lake BELA
## Lava_Lake                     Lava_Lake BELA
## North_Killeak_Lake   North_Killeak_Lake BELA
## White_Fish_Lake         White_Fish_Lake BELA
head(net$edges)
##             x         y          start_node      xend
## 1 0.002877161 0.5690414 Devil_Mountain_Lake 0.1309050
## 2 0.002877161 0.5690414 Devil_Mountain_Lake 0.1907489
## 3 0.002877161 0.5690414 Devil_Mountain_Lake 0.7317422
## 4 0.002877161 0.5690414 Devil_Mountain_Lake 1.0000000
## 5 0.002877161 0.5690414 Devil_Mountain_Lake 0.9921610
## 6 0.002877161 0.5690414 Devil_Mountain_Lake 0.6675084
##         yend           end_node similarity
## 1 0.72817176        Imuruk_Lake  21.403954
## 2 0.08256005      Kuzitrin_Lake  37.549555
## 3 0.58673776          Lava_Lake  22.717833
## 4 0.00000000 North_Killeak_Lake   9.342952
## 5 0.67375977    White_Fish_Lake  13.719374
## 6 0.82172228       Iniakuk_Lake  19.539621
```

These outputs are easy to plot with! `buildNetwork()` returns node and edge coordinates from a force-directed layout, ready for ggplot. Edges are drawn with `geom_segment()`, nodes with `geom_point()`. For `buildNetwork()`, the `edgelist` should have node names in columns 1 and 2 (`lake_sample_1`, `lake_sample_2` here). If a third column is present it is treated as the edge weight, and any additional columns are carried through as edge attributes. `node_attributes` is joined onto the nodes so they can be colored by something already known about the samples.


``` r
ggplot() +
  geom_segment(
    data = net$edges,
    aes(
      x = x, y = y, xend = xend, yend = yend,
      linewidth = similarity,
      alpha = similarity
    ),
    color = "grey40"
  ) +
  geom_point(
    data = net$nodes,
    aes(x = x, y = y, fill = park),
    shape = 21, size = 3.2, color = "black", stroke = 0.2
  ) +
  scale_linewidth_continuous(range = c(0.2, 1.4)) +
  scale_alpha_continuous(range = c(0.15, 0.8)) +
  guides(alpha = "none") +
  theme_void() +
  theme(legend.position = "bottom")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-297-1.png" alt="A similarity network of Alaskan lakes drawn with no threshold. Each point is one of twenty lakes, positioned by a force-directed layout, with fill color showing which of three national parks the lake sits in. Each line is an edge joining a pair of lakes, with line width and opacity both encoding similarity, calculated as 1 / (1 + scaled euclidean distance). Because no threshold has been applied, every pair of lakes is joined, which produces the 'hairball' seen here. Node positions carry no information. Data are from the 'alaska_lake_data' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-297)A similarity network of Alaskan lakes drawn with no threshold. Each point is one of twenty lakes, positioned by a force-directed layout, with fill color showing which of three national parks the lake sits in. Each line is an edge joining a pair of lakes, with line width and opacity both encoding similarity, calculated as 1 / (1 + scaled euclidean distance). Because no threshold has been applied, every pair of lakes is joined, which produces the 'hairball' seen here. Node positions carry no information. Data are from the 'alaska_lake_data' dataset used in UMD CHEM5725.</p>
</div>

Well, that is a network, but all points are connected, making it a hairball. What we need to do is define, using a threshold, which connections are sufficiently strong to constitute a connection between the two nodes:


``` r
net_10 <- buildNetwork(
  edgelist = filter(alaska_edges, similarity > 10),
  node_attributes = select(alaska_lake_data_wide, lake, park)
)
## buildNetwork: every repeated node pair (A->B and B->A) had matching edge attributes, so the network is treated as undirected and 344 edges were collapsed to 172. Set directed = TRUE to keep both directions.
net_20 <- buildNetwork(
  edgelist = filter(alaska_edges, similarity > 20),
  node_attributes = select(alaska_lake_data_wide, lake, park)
)
## buildNetwork: every repeated node pair (A->B and B->A) had matching edge attributes, so the network is treated as undirected and 222 edges were collapsed to 111. Set directed = TRUE to keep both directions.
net_25 <- buildNetwork(
  edgelist = filter(alaska_edges, similarity > 25),
  node_attributes = select(alaska_lake_data_wide, lake, park)
)
## buildNetwork: every repeated node pair (A->B and B->A) had matching edge attributes, so the network is treated as undirected and 120 edges were collapsed to 60. Set directed = TRUE to keep both directions.
net_30 <- buildNetwork(
  edgelist = filter(alaska_edges, similarity > 30),
  node_attributes = select(alaska_lake_data_wide, lake, park)
)
## buildNetwork: every repeated node pair (A->B and B->A) had matching edge attributes, so the network is treated as undirected and 36 edges were collapsed to 18. Set directed = TRUE to keep both directions.

net_10$nodes$threshold <- 10
net_10$edges$threshold <- 10
net_20$nodes$threshold <- 20
net_20$edges$threshold <- 20
net_25$nodes$threshold <- 25
net_25$edges$threshold <- 25
net_30$nodes$threshold <- 30
net_30$edges$threshold <- 30

net$nodes <- rbind(net_10$nodes, net_20$nodes, net_25$nodes, net_30$nodes)
net$edges <- rbind(net_10$edges, net_20$edges, net_25$edges, net_30$edges)
```


``` r
ggplot() +
  geom_segment(
    data = net$edges,
    aes(
      x = x, y = y, xend = xend, yend = yend,
      linewidth = similarity,
      alpha = similarity
    ),
    color = "grey40"
  ) +
  geom_point(
    data = net$nodes,
    aes(x = x, y = y, fill = park),
    shape = 21, size = 3.2, color = "black", stroke = 0.2
  ) +
  facet_grid(.~threshold) +
  scale_linewidth_continuous(range = c(0.2, 1.4)) +
  scale_alpha_continuous(range = c(0.15, 0.8)) +
  guides(alpha = "none") +
  theme_void() +
  theme(legend.position = "bottom")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-299-1.png" alt="The same similarity network drawn at four similarity thresholds. Each panel shows the twenty Alaskan lakes as points, colored by park, joined by an edge only where the similarity between that pair exceeds the threshold given above the panel (10, 20, 25 and 30, left to right). Line width and opacity encode similarity. Raising the threshold removes weak edges and eventually breaks the network into separate pieces, so the structure you see is a consequence of a chosen threshold rather than a property of the lakes. Data are from the 'alaska_lake_data' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-299)The same similarity network drawn at four similarity thresholds. Each panel shows the twenty Alaskan lakes as points, colored by park, joined by an edge only where the similarity between that pair exceeds the threshold given above the panel (10, 20, 25 and 30, left to right). Line width and opacity encode similarity. Raising the threshold removes weak edges and eventually breaks the network into separate pieces, so the structure you see is a consequence of a chosen threshold rather than a property of the lakes. Data are from the 'alaska_lake_data' dataset used in UMD CHEM5725.</p>
</div>

Minor note: a long-style distance matrix lists every pair twice, once as A to B and once as B to A, with the same distance both times. `buildNetwork()` spots this, keeps one edge per pair, and prints a message reporting that it has treated the network as undirected. That is the right thing to do here, and we will come back to *why* (and to when it is the wrong thing to do) under "directed and undirected", below.

**The nodes are whatever is in the rows.** Everything above put one lake per row and thirteen analytes per column, so the network joins lakes. Nothing about the method requires that, and often it is the *measured variables* we want a network of rather than the samples: which analytes track each other across the lakes, which genes are switched on together across a set of samples. Putting the variables in the rows instead (pivoting on the sample name rather than on the variable name) makes the same pipeline return edges between variables.

Two things change when we do this, and both will bite. First, `scale_variance` scales **columns**, and the columns are now the samples, so it no longer puts the variables on an equal footing, which is usually the whole reason for using it. Scale each variable *before* pivoting instead, and then ask for `scale_variance = FALSE`. Second, with a single `columns_w_sample_ID_info`, the long output names its two node columns `sample_unique_ID_sample_1` and `sample_unique_ID_sample_2` rather than after the ID column, so they are worth renaming for an edge list that reads clearly.


``` r
alaska_lake_data %>%
  select(lake, element, mg_per_L) %>%
  group_by(element) %>%
  mutate(mg_per_L = as.numeric(scale(mg_per_L))) %>%
  ungroup() %>%
  pivot_wider(names_from = "lake", values_from = "mg_per_L") -> elements_wide

element_edges <- runMatrixAnalysis(
    data = elements_wide,
    analysis = "dist",
    output_format = "long",
    scale_variance = FALSE,
    columns_w_values_for_single_analyte = colnames(elements_wide)[2:21],
    columns_w_sample_ID_info = c("element")
) %>%
  select(element_1 = sample_unique_ID_sample_1, element_2 = sample_unique_ID_sample_2, distance) %>%
  mutate(similarity = 1 / (1 + distance) * 100)
## Replacing NAs in your data with mean

head(arrange(element_edges, desc(similarity)), 4)
## # A tibble: 4 × 4
##   element_1 element_2 distance similarity
##   <chr>     <chr>        <dbl>      <dbl>
## 1 Cl        Na           0.168       85.6
## 2 Na        Cl           0.168       85.6
## 3 Cl        Br           0.201       83.3
## 4 Br        Cl           0.201       83.3
```

The two analytes that track each other most closely across the twenty lakes are chloride and sodium, with chloride and bromide just behind. That is a reassuring thing to find, because it is salt, and it is a result about the analytes that the lake network could not have told us.

#### concept check {-}

Fill in the blank so that a large distance turns into a small similarity. Press Run.

<div class="webr-cell"><textarea class="webr-code">tibble(distance = c(0.5, 2, 8)) %>%
  mutate(similarity = 1 / (1 + ____) * 100)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Edges are drawn thick when their weight is large. Distance runs the other way round, so feeding raw distance in as the weight draws the least similar pairs as the most strongly connected.">
<p class="scq">Self-check: what happens if you use raw distance as the edge weight instead of inverting it first?</p>
<label><input type="radio"> Nothing; distance and similarity are interchangeable as edge weights</label>
<label><input type="radio"> The most dissimilar pairs get drawn as the most strongly connected</label>
<label><input type="radio"> The network becomes directed</label>
</div>

<hr>

## interaction networks {-}

The networks in the previous section were built from properties of the subjects we measured (lake pH, water temp, etcetera). But what if each observation *itself* is an edge: an origin-and-destination table of journeys, a ledger of letters sent between cities, a record of which proteins were observed to bind which, and so forth. In such data sets, the edge list *is* the raw data, instead of something we compute from a data matrix. Accordingly, we do not need to choose whether or not to scale, nor to pick a threshold: there is nothing to pick, because the edges are the observations. Three things become possible here that were not possible in a similarity network:

**Direction.** An observed edge often has a direction: A sent to B is not the same fact as B sent to A. A similarity network can never show this, because distance is symmetric: if lake A is close to lake B, then lake B is exactly that close to lake A, always. And when a network *is* directed, the asymmetry is often the finding: a node that sends far more than it receives is a result in and of itself.

**Weight as a count.** An edge can document how many times the thing happened, which is a real quantity in the world, not a transformation of a distance.

**Structure.** Because the edges are facts rather than resemblances, questions about the shape of the graph become meaningful: how many separate pieces are there, which nodes hold them together, and what breaks if a node is removed. In a similarity network every node is joined to every other until we impose a threshold, as we saw above, so the shape of that graph is mostly a consequence of the number we picked. In an interaction network, the shape is a property of the world.

On the operational end of things, `buildNetwork()` already accepts a bare two-column edge list, with weights optional, so no new tooling is needed for these sorts of data sets. Let's look at an example. We will use two data sets that come with `phylochemistry`: `passenger_flows`, a ledger of how many passengers flew between pairs of US airports, and `us_airports`, which tells us something about each airport.



``` r
us_airports
## # A tibble: 29 × 7
##    airport name        city  state region latitude longitude
##    <chr>   <chr>       <chr> <chr> <chr>     <dbl>     <dbl>
##  1 ATL     Hartsfield… Atla… GA    lower…     33.6     -84.4
##  2 ORD     Chicago O'… Chic… IL    lower…     42.0     -87.9
##  3 DFW     Dallas/For… Dall… TX    lower…     32.9     -97.0
##  4 DEN     Denver Int… Denv… CO    lower…     39.9    -105. 
##  5 LAX     Los Angele… Los … CA    lower…     33.9    -118. 
##  6 JFK     John F. Ke… New … NY    lower…     40.6     -73.8
##  7 SFO     San Franci… San … CA    lower…     37.6    -122. 
##  8 SEA     Seattle-Ta… Seat… WA    lower…     47.5    -122. 
##  9 PDX     Portland I… Port… OR    lower…     45.6    -123. 
## 10 MSP     Minneapoli… Minn… MN    lower…     44.9     -93.2
## # ℹ 19 more rows
passenger_flows
## # A tibble: 192 × 3
##    origin destination passengers
##    <chr>  <chr>            <dbl>
##  1 ANC    BET               9290
##  2 ANC    FAI              19360
##  3 ANC    JNU              14650
##  4 ANC    OME               5140
##  5 ANC    OTZ               4020
##  6 ANC    SIT               5810
##  7 ATL    BOS              69040
##  8 ATL    CLT              73400
##  9 ATL    DEN              58310
## 10 ATL    DFW              75820
## # ℹ 182 more rows
```

Note that `passenger_flows` is already an edge list: two columns naming the nodes, and a third carrying the weight. That is all `buildNetwork()` needs. Because each row is a directed fact (passengers who flew *from* the origin *to* the destination), we pass `directed = TRUE`.


``` r
library(ggrepel)
air_net <- buildNetwork(
  edgelist = passenger_flows,
  node_attributes = us_airports,
  directed = TRUE
)

ggplot() +
  geom_segment(
    data = air_net$edges,
    aes(
      x = x, y = y, xend = xend, yend = yend,
      linewidth = passengers,
      alpha = passengers
    ),
    color = "grey40"
  ) +
  geom_point(
    data = air_net$nodes,
    aes(x = x, y = y),
    shape = 21, size = 3.2, color = "black", stroke = 0.2
  ) +
  geom_text_repel(
    data = air_net$nodes,
    aes(x = x, y = y, label = paste(city, state)),
    max.overlaps = Inf, size = 3
  ) +
  scale_linewidth_continuous(range = c(0.2, 1.4)) +
  scale_alpha_continuous(range = c(0.15, 0.8)) +
  guides(alpha = "none") +
  theme_void() +
  theme(legend.position = "bottom")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-302-1.png" alt="An interaction network of US passenger air travel. Each point is one of twenty-nine airports, labeled with its city and state and positioned by a force-directed layout. Each line is a route on which passengers were recorded flying, with line width and opacity both encoding the number of passengers. Node positions carry no geographic information; the only content of the figure is which airports are joined to which. Data are the simulated 'passenger_flows' and 'us_airports' datasets used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-302)An interaction network of US passenger air travel. Each point is one of twenty-nine airports, labeled with its city and state and positioned by a force-directed layout. Each line is a route on which passengers were recorded flying, with line width and opacity both encoding the number of passengers. Node positions carry no geographic information; the only content of the figure is which airports are joined to which. Data are the simulated 'passenger_flows' and 'us_airports' datasets used in UMD CHEM5725.</p>
</div>

#### concept check {-}

Fill in the blank to sort the routes so the busiest one is at the top. Press Run.

<div class="webr-cell"><textarea class="webr-code">passenger_flows %>%
  arrange(desc(____)) %>%
  head()</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Every row of this table is a journey that was actually recorded, so the edges are the raw data. There is nothing for us to compute, and so nothing for us to threshold.">
<p class="scq">Self-check: why is there no threshold to choose for this network?</p>
<label><input type="radio"> Because the data set is too small for a threshold to make a difference</label>
<label><input type="radio"> Because each row is an observed journey, so the edges are the data rather than something we calculated</label>
<label><input type="radio"> Because the network is directed, and thresholds only apply to undirected networks</label>
</div>

<hr>

## interpreting networks {-}

### directed and undirected {-}

An edge either has a direction or it does not, and the case in which a given analysis lies is a property of the relationship measured in the data.

Some relationships are **mutual**. Two proteins bind each other. Two lakes resemble each other. Two towers are within sight of each other. There is no "from" and no "to" here; the edge is simply a pair, and we call such a network **undirected** and draw it with plain lines. Every similarity network is undirected, for the reason given above: distance is symmetric, so there is nothing else it could be.

Other relationships are **oriented**. A passenger flies from Seattle to Ketchikan. One protein phosphorylates another. Here "A to B" and "B to A" are two different facts, and they can carry different numbers. We call such a network **directed** and draw it with arrows. Only an interaction network can be directed.

One case in between that can cause confusion: sometimes a directed network turns out to be almost perfectly balanced: roughly as many passengers fly Seattle to Ketchikan as fly Ketchikan to Seattle. It is tempting to call that network undirected and collapse the two rows into one. Resist. The network is still directed, and the balance is a *result*, one that would be destroyed the moment it is collapsed, because afterwards the analyst can no longer ask which airports send more than they receive. Undirected means direction was never defined. Balanced means direction was defined, and came out even.

This is also why `buildNetwork()` cannot make the call about directed versus undirected for a user. When it sees "A to B" and "B to A" carrying identical values, it assumes the network is undirected, keeps one edge per pair, and prints a message saying so. That is the right guess for a long-style distance matrix, where the pair is simply listed twice, and the wrong guess for a flight ledger that happens to be balanced. The numbers look the same in both cases; only the analyst knows which one is in hand. Say so with `directed = TRUE` or `directed = FALSE`.

#### concept check {-}

Fill in the blank so that both directions of the Seattle to Ketchikan route come back. Press Run.

<div class="webr-cell"><textarea class="webr-code">passenger_flows %>%
  filter(origin %in% c("SEA", "____"), destination %in% c("SEA", "KTN"))</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Those two rows are two separate facts that happen to be close in size. Merging them would hide the balance rather than report it, and would make questions like which airports send more than they receive impossible to ask.">
<p class="scq">Self-check: the two rows carry almost the same number of passengers. What should you do with them?</p>
<label><input type="radio"> Merge them into one undirected edge, since they are near enough equal</label>
<label><input type="radio"> Keep them as two directed edges; the near-balance is a result, and merging would throw it away</label>
<label><input type="radio"> Drop the smaller of the two, since it is within the noise</label>
</div>

<hr>

### node summaries {-}

The simplest node-level summary is **degree**: how many other nodes a node connects to. For an edge list, this is just counting how many times each node is listed, which is `group_by()` and `summarize()` from the wrangling chapter applied to a network. In a directed network, degree splits in two: **out-degree** (how many places can be reached *from* here) and **in-degree** (how many places reach here), so we count each column separately and join the results. Note the `airport = origin` inside `group_by()`: that names the grouping column as it is created, which saves renaming it afterwards and means both tables come out with a column of the same name to join on.


``` r
passenger_flows %>%
  group_by(airport = origin) %>%
  summarize(out_degree = n()) -> out_degree

passenger_flows %>%
  group_by(airport = destination) %>%
  summarize(in_degree = n()) -> in_degree

full_join(out_degree, in_degree, by = "airport") %>%
  arrange(desc(out_degree))
## # A tibble: 29 × 3
##    airport out_degree in_degree
##    <chr>        <int>     <int>
##  1 ATL             15        15
##  2 LAX             14        14
##  3 ORD             14        14
##  4 SEA             11        11
##  5 SFO             11        11
##  6 DEN             10        10
##  7 DFW              9         9
##  8 HNL              9         9
##  9 LAS              8         8
## 10 PHX              8         8
## # ℹ 19 more rows
```

If the edges carry counts, we can also ask for **strength**, or total volume: the same grouping, but summing the passengers instead of counting the rows. Notice that degree and strength do not have to agree, and that neither of them is the same question as "which airport matters most". That last one turns out to need a different approach altogether (see below).



``` r
passenger_flows %>%
  group_by(airport = origin) %>%
  summarize(passengers_out = sum(passengers)) -> passengers_out

passenger_flows %>%
  group_by(airport = destination) %>%
  summarize(passengers_in = sum(passengers)) -> passengers_in

full_join(passengers_out, passengers_in, by = "airport") %>%
  mutate(total_passengers = passengers_out + passengers_in) %>%
  arrange(desc(total_passengers))
## # A tibble: 29 × 4
##    airport passengers_out passengers_in total_passengers
##    <chr>            <dbl>         <dbl>            <dbl>
##  1 ATL             949320        948300          1897620
##  2 LAX             720780        669520          1390300
##  3 ORD             680120        664860          1344980
##  4 SFO             493050        476020           969070
##  5 DEN             466700        457170           923870
##  6 DFW             400880        404790           805670
##  7 JFK             386610        382780           769390
##  8 HNL             338940        398300           737240
##  9 LAS             355340        346350           701690
## 10 SEA             341220        332130           673350
## # ℹ 19 more rows
```

#### concept check {-}

Fill in the blank with the function that adds up the passengers on each airport's outbound routes. Press Run.

<div class="webr-cell"><textarea class="webr-code">passenger_flows %>%
  group_by(origin) %>%
  summarize(passengers_out = ____(passengers)) %>%
  arrange(desc(passengers_out))</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Degree counts connections and ignores their size; strength adds up the traffic and ignores how many partners it came from. An airport with four busy routes and one with twenty quiet ones can have the same strength and very different degrees.">
<p class="scq">Self-check: what is the difference between a node&rsquo;s degree and its strength?</p>
<label><input type="radio"> Degree counts how many other nodes it joins to; strength adds up the traffic carried on those connections</label>
<label><input type="radio"> They are two names for the same number</label>
<label><input type="radio"> Degree only applies to directed networks, and strength only to undirected ones</label>
</div>

<hr>

### node removal {-}

Degree and strength both answer "how much?", but neither answers "does this node matter?". The cheapest way to ask the second question is to delete a node and see what happens to everything else. Deleting a node just means dropping every edge that touches it, which is a single `filter()`. Let's do it twice: once for the busiest airport in the network, and once for one of the lowest-traffic airports.


``` r
passenger_flows %>%
  filter(origin != "ATL", destination != "ATL") -> flows_no_atlanta

passenger_flows %>%
  filter(origin != "KTN", destination != "KTN") -> flows_no_ketchikan
```

Now we rebuild and plot each one, in exactly the same way we compared thresholds earlier:


``` r
net_no_atlanta <- buildNetwork(
  edgelist = flows_no_atlanta,
  node_attributes = us_airports,
  directed = TRUE
)
net_no_ketchikan <- buildNetwork(
  edgelist = flows_no_ketchikan,
  node_attributes = us_airports,
  directed = TRUE
)

net_no_atlanta$nodes$removed <- "Atlanta removed (busiest)"
net_no_atlanta$edges$removed <- "Atlanta removed (busiest)"
net_no_ketchikan$nodes$removed <- "Ketchikan removed (27th of 29)"
net_no_ketchikan$edges$removed <- "Ketchikan removed (27th of 29)"

removal_nodes <- rbind(net_no_atlanta$nodes, net_no_ketchikan$nodes)
removal_edges <- rbind(net_no_atlanta$edges, net_no_ketchikan$edges)
```


``` r
ggplot() +
  geom_segment(
    data = removal_edges,
    aes(
      x = x, y = y, xend = xend, yend = yend,
      linewidth = passengers,
      alpha = passengers
    ),
    color = "grey40"
  ) +
  geom_point(
    data = removal_nodes,
    aes(x = x, y = y),
    shape = 21, size = 3.2, color = "black", stroke = 0.2
  ) +
  facet_grid(.~removed) +
  scale_linewidth_continuous(range = c(0.2, 1.4)) +
  scale_alpha_continuous(range = c(0.15, 0.8)) +
  guides(alpha = "none") +
  theme_void() +
  theme(legend.position = "bottom")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-307-1.png" alt="What happens to the air travel network when a single airport is removed. Each panel shows the network rebuilt after dropping every route touching one airport, with points for the remaining airports and lines for the remaining routes; line width and opacity encode passenger numbers, and the strip above each panel names the airport that was removed. Left: Atlanta, the busiest airport in the data, has been removed, and the remaining airports are all still joined to one another. Right: Ketchikan, which ranks 27th of 29 by passenger volume, has been removed, and the network has fallen into two separate pieces, the smaller of which is the seven Alaskan airports. Data are the simulated 'passenger_flows' and 'us_airports' datasets used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-307)What happens to the air travel network when a single airport is removed. Each panel shows the network rebuilt after dropping every route touching one airport, with points for the remaining airports and lines for the remaining routes; line width and opacity encode passenger numbers, and the strip above each panel names the airport that was removed. Left: Atlanta, the busiest airport in the data, has been removed, and the remaining airports are all still joined to one another. Right: Ketchikan, which ranks 27th of 29 by passenger volume, has been removed, and the network has fallen into two separate pieces, the smaller of which is the seven Alaskan airports. Data are the simulated 'passenger_flows' and 'us_airports' datasets used in UMD CHEM5725.</p>
</div>

Based on the above, we can say the following: take the busiest airport out and the picture barely changes: everything that is left can still be reached from everything else. Take Ketchikan out and the network falls into two clearly separate clumps, with the Alaskan airports floating free of the rest of the country. A node whose removal breaks a network into more pieces than it was in before is called an **articulation point**, and in this data set Ketchikan is the only one.

This is worth pausing on, because it is the one thing a force-directed layout (the kind `buildNetwork()` creates) reports honestly. Where a node sits *within* a clump is arbitrary, as the warning below insists. But whether there is one clump or two is not arbitrary at all: separate pieces drift apart because there are no edges pulling them together. Counting the pieces in the picture is a real measurement.

For numbers rather than a picture in these sorts of node removal analyses, the `igraph` package provides connected components, articulation points, and related measures directly. The further reading section at the end of this chapter is a good place to start on that.

#### concept check {-}

Fill in the blank with the operator that keeps every route *not* touching Ketchikan. Press Run.

<div class="webr-cell"><textarea class="webr-code">passenger_flows %>%
  filter(origin != "KTN", destination ____ "KTN")</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Splitting into two pieces means no path remains between the two groups. Since dropping this one airport is what caused the split, every route between the Alaskan airports and the rest of the country must have passed through it.">
<p class="scq">Self-check: removing Ketchikan splits the network in two. What does that tell you about Ketchikan?</p>
<label><input type="radio"> That it is the busiest airport in the network</label>
<label><input type="radio"> That it is the only link between the Alaskan airports and the rest of the country</label>
<label><input type="radio"> That the force-directed layout was computed with the wrong random seed</label>
</div>

<hr>

### warnings {-}

- **The busiest node in a system can be structurally irrelevant, and a very quiet node can be holding the whole thing together.** We saw this just above: Atlanta carries about 1.9 million passengers, 36% more than Los Angeles behind it, and removing it changes nothing about what can reach what. Ketchikan carries about a hundredth of that traffic, and it is the only thing holding seven of the twenty-nine airports onto the rest of the network. Ranking these airports by volume and working down the list protecting the important ones would have left the airport that actually matters for connectivity third from the bottom. Volume is easy to measure and it is not the same thing as importance.

- **Absolute layout is arbitrary.** The positions of the nodes carry no information. A force-directed layout is a physics simulation that starts the nodes in random positions and runs until they settle, so unless the random seed is fixed, two plots of the *same* network can look nothing alike and neither one is more correct. Never read distance-on-the-page as distance-in-the-data; the only real content is which nodes are joined to which.

- **What an edge means determines what a hub means.** This is the concept this chapter started with. A well-connected node in a similarity network is a data set's *least* distinctive sample: it sits near everything because there is nothing unusual about it. A well-connected node in an interaction network may be the most important thing in the whole system. The two plots look the same, and no amount of staring at the shape of the graph will reveal which one is the case; only knowing whether the graph is a similarity network or an interaction network will.

- **Sometimes a network is a hairball hiding a table.** A network is the right picture when the *connections* are the finding. If the actual finding is "these five samples have high values and these five have low values", a network will say it far worse than a bar chart. Before drawing one, ask what a reader is supposed to learn from an edge. If there is no answer to that, a different plot is probably the right one.

#### concept check {-}

Fill in the blank with the function that shows you just the first few rows, so you can see the quietest airports in the network. Press Run.

<div class="webr-cell"><textarea class="webr-code">passenger_flows %>%
  group_by(origin) %>%
  summarize(total_passengers = sum(passengers)) %>%
  arrange(total_passengers) %>%
  ____(5)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Ketchikan is in that bottom handful, and it is the one airport whose removal breaks the network apart. A volume ranking puts the airport that matters most structurally almost last, which is exactly the trap this chapter is warning about.">
<p class="scq">Self-check: a colleague ranks these airports by passenger volume and proposes protecting the top five first. What is wrong with that plan?</p>
<label><input type="radio"> Nothing; the busiest airports are always the most important ones</label>
<label><input type="radio"> The one airport whose loss would split the network sits near the bottom of that ranking, not the top</label>
<label><input type="radio"> Passenger volume cannot be calculated from this data set</label>
</div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/7_networks.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/7_networks_flowchart.png" alt="Choosing a kind of network. This decision flowchart starts from what a reader should learn from an edge and ends at the kind of network to build, with the buildNetwork setting or the preparation steps that go with it. Yellow boxes are questions about the data and green boxes are recommended networks." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-308)Choosing a kind of network. This decision flowchart starts from what a reader should learn from an edge and ends at the kind of network to build, with the buildNetwork setting or the preparation steps that go with it. Yellow boxes are questions about the data and green boxes are recommended networks.</p>
</div>

The first decision that must be made when working with networks is determining what an edge means. A **similarity network** is built: distances become similarities, and a chosen threshold decides which pairs are joined, so the network is always undirected and its shape depends on that threshold. An **interaction network** is given by the data themselves: each row is an observed connection, there is no threshold, and the edges may be directed. We use a metric called 'degree' to count a node's connections and a metric called 'strength' adds up a node's traffic. However, neither degree nor strength accounts for whether a node holds different portions of a network together (an articulation point) - only removing the node and counting the pieces that remain can tell us about that. Importantly, the positions of nodes in a force-directed layout carry no quantitative information.

:::

| Step | Code from this chapter | What to set |
|---|---|---|
| distances, one row per pair | `runMatrixAnalysis(analysis = "dist", output_format = "long")` | `scale_variance`, `columns_w_values_for_single_analyte`, `columns_w_sample_ID_info`, `distance_method` |
| distance to similarity | `mutate(similarity = 1 / (1 + distance) * 100)` | |
| threshold | `filter(similarity > 20)` | the cutoff (compare several) |
| build the network | `buildNetwork()` | `edgelist` (node names in columns 1 and 2, optional weight in 3), `node_attributes`, `directed` |
| draw it | `geom_segment()` on `net$edges`, `geom_point()` on `net$nodes` | `linewidth` and `alpha` mapped to the weight |
| degree | `group_by(airport = origin) %>% summarize(out_degree = n())` | origin for out-degree, destination for in-degree |
| strength | `summarize(passengers_out = sum(passengers))` | |
| node removal | `filter(origin != "KTN", destination != "KTN")`, then rebuild | the node to remove |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/networks/beacons/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/networks/beacons/cover.png" alt="Line of Sight cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/networks/beacons/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Line of Sight</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Networks &middot; edge lists, degree + critical nodes</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">You are the warden of a chain of beacon towers in the Harrows, and the meltwater will surge tonight. Read the dispatch ledgers to find the station that really holds the network together, then survey the ridges and choose which four fires to light so that no village goes unwarned.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/networks/subway/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/networks/subway/cover.png" alt="The Faintest Line cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/networks/subway/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Faintest Line</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Networks &middot; similarity networks, modules + degree</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">A shift on the derelict railway beneath a dye district, and a lichen that used to make the colour. Turn the gene readings into a similarity network and find the regulator that abundance alone will never point you at, then ride all five lines and file the two stations that appear on no map.</div>
</div>
</div>
</div>

<hr>

## further reading {-}

- [Network Analysis and Visualization with R and igraph](https://kateto.net/netscix2016.html). Katherine Ognyanova's widely used workshop notes, covering edge lists, layouts, degree, centrality and community detection, with worked R code throughout.

- [Network structure and minimum degree](https://doi.org/10.1016/0378-8733(83)90028-X). Seidman's paper introducing k-cores, a durable and easily computed way of describing how densely connected the interior of a network is.

- [ggraph and tidygraph](https://ggraph.data-imaginist.com/). Thomas Lin Pedersen's grammar-of-graphics approach to networks, useful once more control over layout and edge drawing is wanted than a helper function provides.


# hierarchical clustering {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/clustering.png" alt="" width="100%" style="display: block; margin: auto;" />

Hierarchical clustering uses the concept of linkage, a rule for calculating the distance between two groups of samples, to merge the samples in a distance matrix step by step into a tree (a dendrogram), which can then be cut at a chosen height to assign groups or used to order the rows of a heat map. This analysis can be used to answer questions such as "Which samples join the unknown sample at the lowest height in the tree?" or "Which groups do the samples fall into when the tree is cut at this height?"

<hr>

Which samples in a data set are close relatives, which stand apart, and do they fall into groups? Hierarchical clustering answers these questions by merging samples, one pair of groups at a time, into a branching tree of nested groups (a dendrogram), built from the same distance matrix as in the distances and scaling chapter. The tree shows at a glance which samples resemble each other, and cutting across it turns those relationships into groups. In this chapter we use trees to find the lake whose water chemistry is closest to an unknown sample, to sort solvents into chemically recognizable families, and to order the rows of a heat map so that blocks of similar samples sit together. Along the way we cover the decisions that shape the result: which linkage rule builds the tree, how to read it, and where to cut it. Trees return in the flat clustering chapter, which sorts samples into groups without building one, and in the phylogenies chapters, where a tree records evolutionary history.

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","tidyr","ggplot2","readr"], datasets: [{ name: "alaska_lake_data", url: "/phylochemistry/sample_data/alaska_lake_data.csv" }, { name: "solvents", url: "/phylochemistry/sample_data/solvents.csv" }], setup: "suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(readr)}); alaska_lake_data_wide <- tidyr::pivot_wider(dplyr::select(alaska_lake_data, -element_type), names_from = 'element', values_from = 'mg_per_L'); solvent_properties <- c('boiling_point','melting_point','density','relative_polarity','formula_weight','refractive_index')" };
</script>

## linkage dendrograms {-}

Consider the Alaska lakes dataset: which lake is most similar, chemically speaking, to Lake Narvakrak? Answering this requires calculating numeric distances between samples based on their chemical properties, just as we did in the distances and scaling chapter, and then building a tree from those distances. We can do it all in one step by using `analysis = "hclust"`:


``` r
alaska_lake_data_wide <- tidyr::pivot_wider(dplyr::select(alaska_lake_data, -element_type), names_from = 'element', values_from = 'mg_per_L')

AK_lakes_clustered <- runMatrixAnalysis(
    data = alaska_lake_data_wide,
    analysis = c("hclust"),
    scale_variance = TRUE,
    agglomeration_method = "ward.D2",
    columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
    columns_w_sample_ID_info = c("lake", "park")
)
AK_lakes_clustered
## # A tibble: 39 × 26
##    sample_unique_ID   lake  park  parent  node branch.length
##    <chr>              <chr> <chr>  <int> <int>         <dbl>
##  1 Devil_Mountain_La… Devi… BELA      31     1         0.973
##  2 Imuruk_Lake_BELA   Imur… BELA      39     2         0.820
##  3 Kuzitrin_Lake_BELA Kuzi… BELA      38     3         0.703
##  4 Lava_Lake_BELA     Lava… BELA      33     4         0.743
##  5 North_Killeak_Lak… Nort… BELA      22     5         4.09 
##  6 White_Fish_Lake_B… Whit… BELA      22     6         4.09 
##  7 Iniakuk_Lake_GAAR  Inia… GAAR      29     7         1.27 
##  8 Kurupa_Lake_GAAR   Kuru… GAAR      36     8         0.954
##  9 Lake_Matcharak_GA… Lake… GAAR      36     9         0.954
## 10 Lake_Selby_GAAR    Lake… GAAR      37    10         1.12 
## # ℹ 29 more rows
## # ℹ 20 more variables: label <chr>, isTip <lgl>, x <dbl>,
## #   y <dbl>, branch <dbl>, angle <dbl>, bootstrap <dbl>,
## #   water_temp <dbl>, pH <dbl>, C <dbl>, N <dbl>, P <dbl>,
## #   Cl <dbl>, S <dbl>, F <dbl>, Br <dbl>, Na <dbl>,
## #   K <dbl>, Ca <dbl>, Mg <dbl>
```

It works! Now we can plot our cluster diagram with a ggplot add-on called ggtree. We've seen that ggplot takes a "data" argument (i.e. `ggplot(data = <some_data>) + geom_*()` etc.). In contrast, ggtree takes an argument called `tr`, though with the output of the `runMatrixAnalysis()` function, these two (`data` and `tr`) can be treated the same, so, use: `ggtree(tr = <output_from_runMatrixAnalysis>) + geom_*()` etc.

Note that `ggtree` also comes with several great new geoms: `geom_tiplab()` and `geom_tippoint()`. Let's try those out:


``` r
library(ggtree)
AK_lakes_clustered %>%
ggtree() +
  geom_tiplab() +
  geom_tippoint() +
  theme_classic() +
  scale_x_continuous(limits = c(0,10))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-331-1.png" alt="A first, unstyled dendrogram of the Alaskan lakes. A tree diagram in which each tip is one lake and each join is the merge of two groups, with the horizontal position of a join recording how far apart those two groups were when they merged; joins near the root therefore mark very different groups. Tip labels are the combined lake and park identifiers, and every tip is drawn at the same horizontal position because a hierarchical clustering dendrogram is ultrametric. Data are the 'alaska_lake_data' dataset used in UMD CHEM5725, clustered on thirteen scaled analytes with Ward linkage." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-331)A first, unstyled dendrogram of the Alaskan lakes. A tree diagram in which each tip is one lake and each join is the merge of two groups, with the horizontal position of a join recording how far apart those two groups were when they merged; joins near the root therefore mark very different groups. Tip labels are the combined lake and park identifiers, and every tip is drawn at the same horizontal position because a hierarchical clustering dendrogram is ultrametric. Data are the 'alaska_lake_data' dataset used in UMD CHEM5725, clustered on thirteen scaled analytes with Ward linkage.</p>
</div>

Cool! Though that plot could use some tweaking... let's try:


``` r
AK_lakes_clustered %>%
ggtree() +
    geom_tiplab(aes(label = lake), offset = 0.2, align = TRUE) +
    geom_tippoint(shape = 21, aes(fill = park), size = 4) +
    scale_x_continuous(limits = c(0,12)) +
    scale_fill_brewer(palette = "Set1") +
    # theme_classic() +
    theme(
      legend.position = c(0.2,0.8)
    )
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-332-1.png" alt="The same dendrogram, with lake names as tip labels and park identity shown on the tips. A tree diagram in which each tip is one of twenty Alaskan lakes, the tip label gives the lake name, and the fill color of the tip point gives the national park the lake sits in (BELA, GAAR or NOAT). Each join marks the merge of two groups and is positioned at the distance at which they merged. North Killeak and White Fish join only at the far right, which marks them as the two most distinctive lakes in the set. Data are the 'alaska_lake_data' dataset used in UMD CHEM5725, clustered on thirteen scaled analytes with Ward linkage." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-332)The same dendrogram, with lake names as tip labels and park identity shown on the tips. A tree diagram in which each tip is one of twenty Alaskan lakes, the tip label gives the lake name, and the fill color of the tip point gives the national park the lake sits in (BELA, GAAR or NOAT). Each join marks the merge of two groups and is positioned at the distance at which they merged. North Killeak and White Fish join only at the far right, which marks them as the two most distinctive lakes in the set. Data are the 'alaska_lake_data' dataset used in UMD CHEM5725, clustered on thirteen scaled analytes with Ward linkage.</p>
</div>

Very nice! Since North Killeak and White Fish are so different from the others, we could re-analyze the data with those two removed:


``` r
alaska_lake_data_wide %>%
  filter(!lake %in% c("North_Killeak_Lake","White_Fish_Lake")) -> alaska_lake_data_wide_filtered

runMatrixAnalysis(
    data = alaska_lake_data_wide_filtered,
    analysis = c("hclust"),
    scale_variance = TRUE,
    agglomeration_method = "ward.D2",
    columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide_filtered)[3:15],
    columns_w_sample_ID_info = c("lake", "park")
) %>%
ggtree() +
    geom_tiplab(aes(label = lake), offset = 0.2, align = TRUE) +
    geom_tippoint(shape = 21, aes(fill = park), size = 4) +
    scale_x_continuous(limits = c(0,9)) +
    scale_fill_brewer(palette = "Set1") +
    # theme_classic() +
    theme(
      legend.position = c(0.1,0.85)
    )
## Replacing NAs in your data with mean
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-333-1.png" alt="The Alaskan lakes re-clustered with the two most distinctive lakes removed. A tree diagram of the same form as the previous figure but with eighteen tips: North Killeak and White Fish were dropped before the distances were recomputed. The tip label gives the lake name and the tip fill color gives the national park. Removing the two outliers rescales the horizontal axis, which makes the structure among the remaining lakes readable. Data are the 'alaska_lake_data' dataset used in UMD CHEM5725, clustered on thirteen scaled analytes with Ward linkage." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-333)The Alaskan lakes re-clustered with the two most distinctive lakes removed. A tree diagram of the same form as the previous figure but with eighteen tips: North Killeak and White Fish were dropped before the distances were recomputed. The tip label gives the lake name and the tip fill color gives the national park. Removing the two outliers rescales the horizontal axis, which makes the structure among the remaining lakes readable. Data are the 'alaska_lake_data' dataset used in UMD CHEM5725, clustered on thirteen scaled analytes with Ward linkage.</p>
</div>

#### concept check {-}

Fill in the blank with the analysis that builds a tree by step-by-step merging. Press Run. This one takes a few seconds, and the object it makes is used again later in the chapter.

<div class="webr-cell"><textarea class="webr-code">AK_tree <- runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = "____",
  scale_variance = TRUE,
  agglomeration_method = "ward.D2",
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
)
nrow(AK_tree)
sum(AK_tree$isTip)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Every linkage rule reads the same distance matrix. What differs is how each one turns distances between samples into a distance between groups, and that changes which pair is closest at every step after the first. Change the merge order and you change the tree, without a single distance having moved.">
<p class="scq">Self-check: a colleague re-runs this clustering with agglomeration_method = "single" instead of "ward.D2" and gets a visibly different tree, from the same data and the same distances. How is that possible?</p>
<label><input type="radio"> It is not; a different tree means the distances must have been recomputed differently</label>
<label><input type="radio"> The two rules measure the distance to a group differently, so they merge the same distance matrix in a different order</label>
<label><input type="radio"> Single linkage discards samples that sit too far from any group, which changes the shape of the tree</label>
</div>

Fill in the blank with the column to sort by, so that the closest pair of lakes comes to the top. Press Run.

<div class="webr-cell"><textarea class="webr-code">runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = "dist",
  output_format = "long",
  scale_variance = TRUE,
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
) %>%
  arrange(____) %>%
  head(2)</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="At step 1 every group holds exactly one sample, so the distance between two groups is just the distance between two samples, read straight out of the table. The linkage rule only starts to matter at the second merge, once at least one group holds more than one member. That is why the first join is the one thing all four methods have in common.">
<p class="scq">Self-check: the pair at the top of that table is the first merge the algorithm makes, and it is the same first merge under single, complete, average and Ward linkage. Why do all four agree here?</p>
<label><input type="radio"> Because Ward's method runs first and the other three copy its opening move</label>
<label><input type="radio"> Because the two lakes sit in the same national park</label>
<label><input type="radio"> Because every group still holds a single sample, so distance-to-a-group is just distance-between-samples and the linkage rule has nothing to choose between yet</label>
</div>

<hr>

## agglomeration methods {-}

Hierarchical clustering builds its tree from the leaves to the root using a very simple procedure:

1. Start with every sample in a group of its own.
2. Find the two groups that are closest to each other, and merge them into one group.
3. Repeat step 2 until everything is in a single group.

Each merge becomes a join in the tree, and the position of the join (a node in the tree) records how far apart the two groups were when they merged. Branches that join close to the tips were very similar. Branches that only join near the root were very different. This merging procedure is what `runMatrixAnalysis()` does by default, and it is the only tree-building rule we use in this chapter. (For completeness: the function also takes a `tree_method` argument, which defaults to `"linkage_dendrogram"`, the procedure just described. Its one alternative, `"neighbor_joining"`, is a tree-building rule borrowed from phylogenetics that does not merge groups a pair at a time, and so ignores `agglomeration_method` entirely. We meet it properly in the phylogenies chapter.)

Step 2 hides a question, though. At the start, every group is a single sample, so the distance between two groups is simply the distance between two samples, read straight from the distance matrix. But after the first merge, how far is a group of two samples from a third sample? Or from a group of five? There is no single right answer. The rule chosen is called the **agglomeration method**, or **linkage**, and different rules build different trees from exactly the same distance matrix. In practice, the choice of linkage often changes the tree more than the choice of distance measure does. (Other ways of measuring distance are covered in the distances and scaling chapter.) Either way, the two extremes are the easiest to understand:

- **Single linkage**: the distance between two groups is the distance between their *closest* members. Two groups merge as soon as any one sample in the first is near any one sample in the second.
- **Complete linkage**: the distance between two groups is the distance between their *furthest* members. Two groups only merge once every sample in the first is reasonably close to every sample in the second.

Let's see what difference this makes, using the `solvents` dataset. We will cluster the solvents on six physical properties. (We leave out `vapor_pressure`, because it is missing for five of the solvents.) Everything is identical between the two runs except the agglomeration method:


``` r
solvent_properties <- c(
  "boiling_point", "melting_point", "density",
  "relative_polarity", "formula_weight", "refractive_index"
)

solvents_single <- runMatrixAnalysis(
    data = solvents,
    analysis = c("hclust"),
    scale_variance = TRUE,
    agglomeration_method = "single",
    columns_w_values_for_single_analyte = solvent_properties,
    columns_w_sample_ID_info = c("solvent", "category")
)

solvents_complete <- runMatrixAnalysis(
    data = solvents,
    analysis = c("hclust"),
    scale_variance = TRUE, 
    agglomeration_method = "complete",
    columns_w_values_for_single_analyte = solvent_properties,
    columns_w_sample_ID_info = c("solvent", "category")
)
```

Now let's plot the two trees side by side:


``` r
library(cowplot)
single_plot <- ggtree(solvents_single) +
    geom_tiplab(aes(label = solvent), offset = 0.05, size = 3) +
    geom_tippoint(shape = 21, aes(fill = category), size = 3) +
    scale_x_continuous(limits = c(0, 2.3)) +
    scale_fill_brewer(palette = "Dark2") +
    theme(legend.position = "none")

complete_plot <- ggtree(solvents_complete) +
    geom_tiplab(aes(label = solvent), offset = 0.1, size = 3) +
    geom_tippoint(shape = 21, aes(fill = category), size = 3) +
    scale_x_continuous(limits = c(0, 6)) +
    scale_fill_brewer(palette = "Dark2") +
    theme(legend.position = "right")

plot_grid(single_plot, complete_plot, nrow = 1, rel_widths = c(1, 1.3), labels = c("A", "B"))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-335-1.png" alt="Single and complete linkage build very different trees from identical distances. Two dendrograms of the same thirty-two solvents, in which each tip is one solvent, the tip fill color gives the solvent category recorded in the dataset, and each join is positioned at the distance at which the two groups it joins merged. A) Single linkage, which merges on the closest pair of members and produces a lopsided, staircase-shaped tree in which water, acetic acid and carbon disulfide are left to join at the very end. B) Complete linkage, which merges only once all members are close and produces four compact, chemically recognizable groups. Data are the 'solvents' dataset used in UMD CHEM5725, clustered on six scaled physical properties." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-335)Single and complete linkage build very different trees from identical distances. Two dendrograms of the same thirty-two solvents, in which each tip is one solvent, the tip fill color gives the solvent category recorded in the dataset, and each join is positioned at the distance at which the two groups it joins merged. A) Single linkage, which merges on the closest pair of members and produces a lopsided, staircase-shaped tree in which water, acetic acid and carbon disulfide are left to join at the very end. B) Complete linkage, which merges only once all members are close and produces four compact, chemically recognizable groups. Data are the 'solvents' dataset used in UMD CHEM5725, clustered on six scaled physical properties.</p>
</div>

The two trees were built from identical distances, but they tell very different stories. Single linkage produces a lopsided, staircase-like tree. There are a few small clusters (the small alcohols, the chlorinated solvents), but they hang one after another off a single long backbone, and water, acetic acid, and carbon disulfide are left to join on their own at the very end. Cutting this tree into four groups would give one giant group and three lone solvents. Complete linkage gives compact groups that a chemist would recognize: the small polar protic solvents (water, methanol, ethanol, the propanols, acetic acid, and acetonitrile); the volatile, low-boiling solvents (ether, acetone, ethyl acetate, THF, pentane and hexane); the heavier, higher-boiling solvents (the aromatics, DMF, pyridine, octanol and so on); and the dense chlorinated solvents, which carbon disulfide joins.

Why do we observe those differences? The reason is that solvent properties don't fall into neat, separate boxes. They vary gradually from one solvent to the next. Single linkage follows chains of near neighbors: if A is close to B, and B is close to C, then A and C end up in the same group even if A and C are very different. This is called **chaining**, and on data that form a continuum it strings nearly everything into one long group. Complete linkage refuses to merge two groups until *all* of their members are close, so it cuts the same continuum into compact chunks.

Notice also the colors, which show the dataset's `category` column. Neither tree reproduces those categories, and that is not a failure. The categories record functional groups, but we clustered on physical properties. For example, chlorobenzene behaves like the other aromatics, not like dichloromethane, so that is where it lands.

Single and complete linkage give the most different trees when:

- **the samples form a continuum rather than distinct groups.** Single linkage chains along the gradient, giving a lopsided tree. Complete linkage chops it into compact pieces, giving a more balanced one. This is what happened with the solvents.
- **a few intermediate samples bridge two real groups.** Single linkage uses the bridge to join the two groups early. Complete linkage keeps them apart until late, because their furthest members are still far apart.
- **one large, spread-out group sits next to tight ones.** Complete linkage tends to split the big group into pieces the size of the tight ones. Single linkage follows its actual shape.
- **there are outliers.** Under complete linkage, one extreme sample drags a group's furthest-member distance upwards and delays that group's merges. Single linkage simply leaves the outlier on a long branch of its own that joins at the end.

Single and complete linkage are two extremes, and there are actually two widely used methods that sit between those extremes: **Average linkage** (`"average"`, also called UPGMA) uses the average of all the distances between the members of the two groups. **Ward's method** (`"ward.D2"`) merges whichever pair of groups adds the least to the spread within groups. It behaves like a stricter version of complete linkage, with a strong preference for compact groups of similar size.

Last, and importantly: when the groups in the data are compact and well separated, every method gives essentially the same tree. So running two methods is a check on a result: if the trees from two different methods agree, the grouping is reliable; if they disagree, the data are more of a continuum than a set of clusters, and the "groups" in any one tree should be treated with caution. No matter what, when presenting a figure that contains a tree, it is essential to state which agglomeration method was used, and, ideally, the results from multiple agglomeration methods and whether they agree.

#### concept check {-}

Fill in the blank with the function that returns the smallest value, so that each solvent is paired with the distance to its nearest neighbor. Press Run.

<div class="webr-cell"><textarea class="webr-code">runMatrixAnalysis(
  data = solvents,
  analysis = "dist",
  output_format = "long",
  scale_variance = TRUE,
  columns_w_values_for_single_analyte = solvent_properties,
  columns_w_sample_ID_info = c("solvent", "category")
) %>%
  group_by(solvent_sample_1) %>%
  summarize(nearest_neighbor = ____(distance)) %>%
  arrange(desc(nearest_neighbor)) %>%
  head(4)</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Single linkage merges two groups as soon as any one member of the first is close to any one member of the second. Every solvent except those three has some near neighbor, so the merges run along a chain of near neighbors and sweep almost the whole set into one group. Carbon disulfide, acetic acid and water are stranded precisely because nothing is close to them, so no chain reaches them until the end.">
<p class="scq">Self-check: carbon disulfide, acetic acid, and water top that table, and under single linkage they are also the last three solvents to join. What does single linkage do with the other twenty-nine?</p>
<label><input type="radio"> Chains them into one large group, because each of them has some close neighbor and single linkage merges on the closest pair of members</label>
<label><input type="radio"> Splits them into four compact groups, one for each solvent category in the dataset</label>
<label><input type="radio"> Leaves them unassigned until a cut height is chosen</label>
</div>

<hr>

## dendrogram interpretation {-}

**Read across, not down.** (assuming root->leaves goes left to right or right to left) All of the information is in the horizontal direction. Each node/join sits at the distance at which its two groups merged, so the horizontal distance from the tips back to a node/join indicates how far apart those groups were. Joins close to the tips are groups that merged early because they were alike; joins far out toward the root merged late, because whatever those nodes brought together was not so alike.

**Compare branch lengths, rather than interpreting absolute branch lengths.** These plots are drawn without a numeric axis, and that is deliberate rather than an omission. The horizontal spacing is a faithful rescaling of the distances, so every *comparison* read off the picture is exactly right: which of two joins is deeper, and by what factor. One group merging at twice the distance of another really does look twice as far out from the tips.

**The vertical direction means nothing at all.** (again, assuming root->leaves goes left to right or right to left) The tips are spread evenly down the page so the labels fit in the allocated space and can be read. There is no quantity on the y-axis. Worse, the order itself is arbitrary: at every join, either branch may be drawn above the other, and both drawings are the same tree. A dendrogram can be flipped at any of its joins and still mean exactly what it meant before.

**Two tips sitting next to each other vertically are not necessarily similar.** In the Alaska tree above, Lake Kangilipak and Okoklik Lake are neighbors on the page, and they are indeed the closest pair in the whole data set, 0.78 apart. But White Fish Lake and Wild Lake are also neighbors on the page, and they sit 7.57 apart: nearly ten times as far, and in the most distant fifth of all the pairs in the data. Their lines do not meet until the very last join in the tree. So to judge how related two tips are, ignore how close together they are printed. Trace left from each of them until the two paths meet. That meeting point is their join, and how far out it sits is the answer.

One way to deploy these interpretation methods is to use a dendrogram to make a statement about an unknown sample. For example, suppose that we had measurements from an unknown lake:


``` r
unknown_lake <- data.frame(
  lake = "unknown_lake", park = "unknown_park",
  water_temp = 8.00, pH = 7.55, C = 2.2, N = 0.000, P = 0.001, Cl = 0.65, S = 0.35, F = 0.00,
  Br = 0.00, Na = 0.92, K = 0.14, Ca = 1.65, Mg = 0.23
)
unknown_lake
##           lake         park water_temp   pH   C N     P
## 1 unknown_lake unknown_park          8 7.55 2.2 0 0.001
##     Cl    S F Br   Na    K   Ca   Mg
## 1 0.65 0.35 0  0 0.92 0.14 1.65 0.23
```

... and maybe we want to know "which lake in our Alaska Lakes data set is most similar to the unknown lake?". One method of course would be a distance matrix, but we can also visualize the answer with a dendrogram. For this, we do need an important function: `rbind()`, which binds data together, row-wise. It only works if the items being bound all have the same set of columns. Like this:


``` r
rbind(unknown_lake, alaska_lake_data_wide)
##                   lake         park water_temp   pH    C
## 1         unknown_lake unknown_park       8.00 7.55  2.2
## 2  Devil_Mountain_Lake         BELA       6.46 7.69  3.4
## 3          Imuruk_Lake         BELA      17.38 6.44  4.7
## 4        Kuzitrin_Lake         BELA       8.06 7.45  2.0
## 5            Lava_Lake         BELA      20.18 7.42  8.3
## 6   North_Killeak_Lake         BELA      11.34 8.04  4.3
## 7      White_Fish_Lake         BELA      12.05 7.82 12.3
## 8         Iniakuk_Lake         GAAR       9.10 7.01  3.3
## 9          Kurupa_Lake         GAAR       9.30 7.03  2.1
## 10      Lake_Matcharak         GAAR      10.20 6.95  5.1
## 11          Lake_Selby         GAAR      15.10 7.15  4.2
## 12      Nutavukti_Lake         GAAR      17.60 6.88  4.5
## 13         Summit_Lake         GAAR      11.90 6.45  2.4
## 14       Takahula_Lake         GAAR       9.90 6.88  2.7
## 15         Walker_Lake         GAAR      15.30 7.22  1.3
## 16           Wild_Lake         GAAR       5.50 6.98  6.5
## 17    Desperation_Lake         NOAT       2.95 6.34  2.1
## 18         Feniak_Lake         NOAT       4.51 7.24  1.8
## 19     Lake_Kangilipak         NOAT       5.36 6.56  8.5
## 20      Lake_Narvakrak         NOAT      18.30 7.31  5.8
## 21        Okoklik_Lake         NOAT       6.46 6.87  7.8
##        N     P     Cl     S    F   Br     Na    K    Ca
## 1  0.000 0.001   0.65  0.35 0.00 0.00   0.92 0.14  1.65
## 2  0.028 0.000  10.35  0.62 0.04 0.02   8.92 1.20  5.73
## 3  0.013 0.000   1.18  0.20 0.02 0.00   1.36 0.32  0.96
## 4  0.000 0.000   0.67  0.29 0.01 0.00   0.94 0.19  1.70
## 5  0.017 0.001   2.53  0.59 0.04 0.01   2.93 0.57 11.77
## 6  0.037 0.001 337.23  0.04 0.11 1.08 161.89 8.32 29.75
## 7  0.034 0.006 105.30  0.18 0.05 0.33  54.16 3.48 18.62
## 8  0.141 0.000   0.22 12.09 0.00 0.00   0.57 0.44 40.78
## 9  0.043 0.000   0.13 12.43 0.00 0.00   4.51 0.31 14.68
## 10 0.000 0.000   1.25 13.30 0.00 0.00   5.13 0.74 36.82
## 11 0.107 0.000   0.11  7.92 0.00 0.00   0.46 0.10 12.91
## 12 0.000 0.001   0.18  2.72 0.00 0.00   0.84 0.21 11.78
## 13 0.000 0.001   0.08  3.21   NA   NA   1.07 0.17  4.69
## 14 0.014 0.000   0.23  5.53 0.00 0.00   0.62 0.93 57.64
## 15 0.190 0.001   0.19  5.77 0.00 0.00   0.57 1.18 27.68
## 16 0.130 0.001   0.31 28.68 0.00 0.00   1.40 0.40 48.17
## 17 0.005 0.000   0.20  2.73 0.01 0.00   1.11 0.16  5.87
## 18 0.000 0.000   0.21  4.93 0.01 0.00   0.72 0.17  6.81
## 19 0.005 0.000   0.55  0.55 0.02 0.00   2.20 0.35  6.51
## 20 0.000 0.000   0.76  1.38 0.02 0.00   0.82 0.56 11.52
## 21 0.000 0.000   0.76  1.01 0.02 0.01   1.97 0.48  8.74
##       Mg
## 1   0.23
## 2   4.04
## 3   0.86
## 4   0.26
## 5   2.77
## 6  37.68
## 7  16.16
## 8  11.44
## 9   8.74
## 10  8.56
## 11  2.81
## 12  2.08
## 13  1.86
## 14  7.49
## 15  3.50
## 16 16.42
## 17  3.03
## 18  7.66
## 19  2.63
## 20  1.84
## 21  2.57
```

Then we can run the hierarchical clustering analysis (below). Nice! Looks like the unknown lake is most similar to Kuzitrin Lake.


``` r
runMatrixAnalysis(
    data = rbind(unknown_lake, alaska_lake_data_wide),
    analysis = c("hclust"),
    scale_variance = TRUE,
    agglomeration_method = "ward.D2",
    columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
    columns_w_sample_ID_info = c("lake", "park")
) %>%
ggtree() +
    geom_tiplab(aes(label = lake), offset = 0.2, align = TRUE) +
    geom_tippoint(shape = 21, aes(fill = park), size = 4) +
    scale_x_continuous(limits = c(0,9)) +
    scale_fill_brewer(palette = "Set1") +
    theme(
      legend.position = c(0.1,0.85)
    )
## Replacing NAs in your data with mean
```

<img src="index_files/figure-html/unnamed-chunk-338-1.png" alt="" width="100%" style="display: block; margin: auto;" />

#### concept check {-}

Fill in the blank with the lake that sits next to White Fish Lake on the tree. Press Run, and compare the two distances that come back — both pairs are neighbors on the page.

<div class="webr-cell"><textarea class="webr-code">runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = "dist",
  output_format = "long",
  scale_variance = TRUE,
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
) %>%
  filter((lake_sample_1 == "Lake_Kangilipak" & lake_sample_2 == "Okoklik_Lake") |
         (lake_sample_1 == "White_Fish_Lake" & lake_sample_2 == "____")) %>%
  select(lake_sample_1, lake_sample_2, distance)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Nothing on the vertical axis is a quantity — the tips are spread evenly so their labels can be read, and at every join either branch may be drawn on top. Both drawings are the same tree. Lake Kangilipak and Okoklik Lake are neighbors and 0.78 apart, the closest pair in the data; White Fish Lake and Wild Lake are neighbors too and 7.57 apart, in the most distant fifth of all pairs. Printed adjacency says nothing, so the only way to judge two tips is to trace left from both and find where they meet.">
<p class="scq">Self-check: in the Alaska tree, Lake Kangilipak sits next to Okoklik Lake and White Fish Lake sits next to Wild Lake. Both pairs are neighbors on the page. What does that tell you about the two pairs?</p>
<label><input type="radio"> Both pairs are similar, because neighboring tips are always each other's closest match</label>
<label><input type="radio"> Nothing — vertical position carries no quantity, and these two pairs are in fact the most similar and the least similar in the data</label>
<label><input type="radio"> The first pair is similar and the second is not, which can be read from how far apart they are printed</label>
</div>

<hr>

## cutting a dendrogram {-}

A dendrogram shows how everything in a data set relates to everything else, but it does not, by itself, say which samples belong to which group. Getting groups out of a tree means **cutting across it at a chosen position** (often called a "height", which can be confusing since trees are often drawn with root on the left and tips on the right, but anyway...) Every join "below" the cut has already happened, so the samples under it stay together; every join above the cut is severed, so the branches it would have merged stay apart. The height is the real control, and the number of groups is what falls out of it: cut low, near the tips, and there are many small groups; cut high, near the root, and there are a few large ones. `runMatrixAnalysis()` cuts the tree when it is given a `parameters` argument (the same argument k-means takes in the flat clustering chapter) and adds a `cluster` column to the output, one label per sample. Asking for a height looks like this:


``` r
solvents_cut <- runMatrixAnalysis(
    data = solvents,
    analysis = c("hclust"),
    scale_variance = TRUE,
    agglomeration_method = "complete",
    parameters = c(height = 5),
    columns_w_values_for_single_analyte = solvent_properties,
    columns_w_sample_ID_info = c("solvent", "category")
)

solvents_cut %>%
  filter(isTip) %>%
  group_by(cluster) %>%
  summarize(n_solvents = n())
## # A tibble: 4 × 2
##   cluster   n_solvents
##   <chr>          <int>
## 1 cluster_1          7
## 2 cluster_2          8
## 3 cluster_3         13
## 4 cluster_4          4
```

Cutting at 5 leaves four groups, of 13, 8, 7 and 4 solvents. Note that `cluster` is filled in for the tips only: the internal nodes of a tree are joins, not samples, so they have no group to belong to and are left as `NA`. This is the same convention the `bootstrap` column follows in the other direction, where it is the tips that are `NA`. Coloring the tips by that column shows what the cut actually did:


``` r
ggtree(solvents_cut) +
    geom_tiplab(aes(label = solvent), offset = 0.1, size = 3) +
    geom_tippoint(shape = 21, aes(fill = cluster), size = 3) +
    geom_cut(height = 5) +
    scale_x_continuous(limits = c(0, 6)) +
    scale_fill_brewer(palette = "Set2") +
    theme(legend.position = c(0.15, 0.85))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-340-1.png" alt="The solvent dendrogram cut at a height of 5. A tree diagram in which each tip is one of thirty-two solvents, the tip label gives the solvent name, and the fill color of the tip point gives the group it falls into when the tree is cut at that height. The dashed vertical line is the cut itself: the three joins to its left were severed, leaving the four groups, and every join to its right had already happened and holds its group together. Data are the 'solvents' dataset used in UMD CHEM5725, clustered on six scaled physical properties with complete linkage." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-340)The solvent dendrogram cut at a height of 5. A tree diagram in which each tip is one of thirty-two solvents, the tip label gives the solvent name, and the fill color of the tip point gives the group it falls into when the tree is cut at that height. The dashed vertical line is the cut itself: the three joins to its left were severed, leaving the four groups, and every join to its right had already happened and holds its group together. Data are the 'solvents' dataset used in UMD CHEM5725, clustered on six scaled physical properties with complete linkage.</p>
</div>

The dashed line drawn by `geom_cut()` is the cut. Everything to its right has already merged, so each color is one unbroken piece of the tree; the three joins to its left were severed, which is what left four groups rather than one. Count them on the figure: severing three joins always leaves four pieces. The groups here are the compact families complete linkage found: the dense chlorinated solvents on their own, the polar protic solvents together, and so on.

`geom_cut()` is worth a word, because the obvious thing to reach for does not work. The horizontal axis `ggtree` draws is **not** the cut height: it measures distance from the root, and runs to only half the height of the tree, so `geom_vline(xintercept = 5)` puts the line nowhere near the cut. `geom_cut()` does that conversion, which is why it takes the same height that was passed to `parameters`. Writing the height once guarantees that the picture and the `cluster` column agree. When the tree was cut by number of groups instead, `geom_cut(k = 4)` draws the line in the matching place.

Moving the cut changes the answer, and the whole point of cutting by height is that **the number of groups is something the data hands back, not something chosen in advance**:


``` r
n_groups_at <- function(cut_at) {
  runMatrixAnalysis(
      data = solvents,
      analysis = c("hclust"),
      scale_variance = TRUE,
      agglomeration_method = "complete",
      parameters = c(height = cut_at),
      columns_w_values_for_single_analyte = solvent_properties,
      columns_w_sample_ID_info = c("solvent", "category")
  ) %>%
    filter(isTip) %>%
    pull(cluster) %>%
    unique() %>%
    length()
}

data.frame(height = seq(2,6,0.1)) %>%
  mutate(n_groups = sapply(height, n_groups_at)) %>%
  ggplot(aes(x = height, y = n_groups)) + geom_point() + geom_line()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-341-1.png" alt="The number of groups is not something chosen in advance -- it depends on where the tree is cut. A scatter plot with a connecting line, in which the x axis is the height at which the solvent dendrogram was cut and the y axis is the number of groups that cut leaves. Each point is one cut, taken every 0.1 units from a height of 2 to a height of 6. The curve falls in steps rather than smoothly, and the wide flat stretch from about 4.5 to 5.9 is the stability that argues for reporting four groups. Data are the 'solvents' dataset used in UMD CHEM5725, clustered on six scaled physical properties with complete linkage." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-341)The number of groups is not something chosen in advance -- it depends on where the tree is cut. A scatter plot with a connecting line, in which the x axis is the height at which the solvent dendrogram was cut and the y axis is the number of groups that cut leaves. Each point is one cut, taken every 0.1 units from a height of 2 to a height of 6. The curve falls in steps rather than smoothly, and the wide flat stretch from about 4.5 to 5.9 is the stability that argues for reporting four groups. Data are the 'solvents' dataset used in UMD CHEM5725, clustered on six scaled physical properties with complete linkage.</p>
</div>

Fifteen groups at a height of 2, nine at 3, six at 4, four at 5, and only two at 6. Notice that the four-group result is **stable over a wide stretch**: anywhere from a height of about 4.5 to 5.9 gives the same four groups. That stability is the argument for reporting four. A gap like that in the tree means the next merge happens a long way above the ones before it, so four groups is not a delicate result that a slightly different cut would overturn. A number of groups that only survives a narrow band of heights is one to be suspicious of.

When the number of groups is already known (for example, because the data are clearly telling us so, or because a downstream step needs a fixed number), that number can be asked for directly instead, and `runMatrixAnalysis()` finds the height that delivers it:


``` r
runMatrixAnalysis(
    data = solvents,
    analysis = c("hclust"),
    scale_variance = TRUE,
    agglomeration_method = "complete",
    parameters = c(n_clusters = 4),
    columns_w_values_for_single_analyte = solvent_properties,
    columns_w_sample_ID_info = c("solvent", "category")
) %>%
  filter(isTip) %>%
  group_by(cluster) %>%
  summarize(n_solvents = n())
## # A tibble: 4 × 2
##   cluster   n_solvents
##   <chr>          <int>
## 1 cluster_1          7
## 2 cluster_2          8
## 3 cluster_3         13
## 4 cluster_4          4
```

The same four groups, because a height of 5 and a request for four groups are two ways of describing one cut. The difference is which one is the assumption. Asking for four groups will always return four, even from data with no group structure at all; cutting at a height can return one group, or twenty, and that is information. The flat clustering chapter takes up the question of how to choose a number of groups when there is no tree to read a height off.

#### concept check {-}

Fill in the blank with the height that leaves only two groups. Press Run.

<div class="webr-cell"><textarea class="webr-code">runMatrixAnalysis(
  data = solvents,
  analysis = "hclust",
  scale_variance = TRUE,
  agglomeration_method = "complete",
  parameters = c(height = ____),
  columns_w_values_for_single_analyte = solvent_properties,
  columns_w_sample_ID_info = c("solvent", "category")
) %>%
  filter(isTip) %>%
  group_by(cluster) %>%
  summarize(n_solvents = n())</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Raising the cut can only sever fewer joins, so groups can only merge as the height goes up, never split. Going from 5 to 6 merged three of the four groups into one of 28 and left the chlorinated group of 4 alone. This is also why a cut is not the same as re-running the clustering: the tree never changes, only where it is read.">
<p class="scq">Self-check: cutting at 5 gave groups of 13, 8, 7 and 4. Cutting at 6 gives 28 and 4. What does raising the cut do?</p>
<label><input type="radio"> It re-runs the clustering with different settings, so every solvent may be reassigned</label>
<label><input type="radio"> It splits the larger groups into smaller ones, because a higher cut crosses more joins</label>
<label><input type="radio"> It can only merge groups, never split them — three of the four joined into one group of 28, and the group of 4 was left untouched</label>
</div>

<hr>

## annotating dendrograms {-}

Overlaying sample traits on a ggtree-based plot is straightforward when we combine `ggtree` with `ggplot2`. We begin by running the hierarchical clustering analysis and keeping its output for later plotting.


``` r
hclust_out <- runMatrixAnalysis(
  data = chemical_blooms,
  analysis = c("hclust"),
  scale_variance = TRUE,
  agglomeration_method = "ward.D2",
  columns_w_values_for_single_analyte = colnames(chemical_blooms)[2:10],
  columns_w_sample_ID_info = "label"
)
```

The object returned by `runMatrixAnalysis()` already contains the branch coordinates, so we can pass it directly to `ggtree()` and add tip labels while keeping the tree readable. Note that we should deliberately control the y-axis here, because that will be key for aligning the tree with other plots later.


``` r
tree_plot <- ggtree(hclust_out) +
  geom_tiplab(size = 2, align = TRUE) +
  scale_x_continuous(limits = c(0, 10)) +
  scale_y_continuous(limits = c(0, 80)) +
  theme_classic()
## Scale for y is already present.
## Adding another scale for y, which will replace the existing scale.
tree_plot
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-344-1.png" alt="A dendrogram of the chemical bloom samples, drawn on a deliberately fixed y scale. A tree diagram in which each tip is one of seventy-eight samples, the tip label is the sample identifier, and each join is positioned at the distance at which the two groups it joins merged. The y axis is fixed to the range 0 to 80 so that this panel can later be aligned tip-for-tip with a heat map of the same samples. Data are the 'chemical_blooms' dataset used in UMD CHEM5725, clustered on nine scaled compound classes with Ward linkage." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-344)A dendrogram of the chemical bloom samples, drawn on a deliberately fixed y scale. A tree diagram in which each tip is one of seventy-eight samples, the tip label is the sample identifier, and each join is positioned at the distance at which the two groups it joins merged. The y axis is fixed to the range 0 to 80 so that this panel can later be aligned tip-for-tip with a heat map of the same samples. Data are the 'chemical_blooms' dataset used in UMD CHEM5725, clustered on nine scaled compound classes with Ward linkage.</p>
</div>

Next, reshape the tip-level measurements to long form so each chemical becomes its own column of tiles. Because we reuse the `y` coordinate supplied by `ggtree`, the tiles inherit the same vertical order as the tips in the tree. Note that we remove the other columns in the hclust output for simplicity, since they are only needed if we want to draw the full tree. Note that we also control the y-axis here to make sure it has the same bounds (limits) as the tree we made previously.


``` r
heat_plot <- hclust_out %>%
  filter(isTip) %>%
  select(-parent, -node, -branch.length, -label, -isTip, -x, -branch, -angle, -bootstrap) %>%
  pivot_longer(cols = 3:11, names_to = "chemical", values_to = "abundance") %>%
  ggplot(aes(x = chemical, y = y, fill = abundance)) +
  geom_tile() +
  scale_y_continuous(limits = c(0, 80)) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
heat_plot
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-345-1.png" alt="Compound abundances for the same samples, in the tree's own tip order. A heat map in which each column is one of nine compound classes, each row is one sample, and fill color gives that compound class's abundance in that sample. The y axis reuses the y coordinate supplied by ggtree rather than the sample name, so the rows appear in the order the tips appear in the dendrogram. Data are the 'chemical_blooms' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-345)Compound abundances for the same samples, in the tree's own tip order. A heat map in which each column is one of nine compound classes, each row is one sample, and fill color gives that compound class's abundance in that sample. The y axis reuses the y coordinate supplied by ggtree rather than the sample name, so the rows appear in the order the tips appear in the dendrogram. Data are the 'chemical_blooms' dataset used in UMD CHEM5725.</p>
</div>

With matching y scales, `plot_grid()` can align the tree and the heat map so the tiles line up with the corresponding samples. Using `align = "h"` snaps them together horizontally, and `axis = "tb"` keeps the panel heights consistent.


``` r
plot_grid(tree_plot, heat_plot, axis = "tb", align = "h", labels = c("A", "B"))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-346-1.png" alt="The dendrogram and the heat map aligned. A two-panel figure combining the tree and the compound heat map on a shared y scale, so that each row of tiles sits beside the tip it belongs to and blocks of chemically similar samples can be read off directly. A) The dendrogram, each tip one sample. B) The heat map, each column one compound class and fill color giving abundance. Data are the 'chemical_blooms' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-346)The dendrogram and the heat map aligned. A two-panel figure combining the tree and the compound heat map on a shared y scale, so that each row of tiles sits beside the tip it belongs to and blocks of chemically similar samples can be read off directly. A) The dendrogram, each tip one sample. B) The heat map, each column one compound class and fill color giving abundance. Data are the 'chemical_blooms' dataset used in UMD CHEM5725.</p>
</div>

Note: if we were to instead build the heat map directly from the raw `chemical_blooms` table, the rows fall back to their alphabetical order and the heat map no longer matches the dendrogram ordering:


``` r
chemical_blooms %>%
  pivot_longer(cols = 2:10, names_to = "chemical", values_to = "abundance") %>%
  ggplot(aes(x = chemical, y = label, fill = abundance)) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-347-1.png" alt="What happens when the heat map is built from the raw table instead. A heat map of the same nine compound classes and the same seventy-eight samples, but with the y axis mapped to the sample name, which orders the rows alphabetically. The blocks visible in the previous figure are gone, because the row order now has nothing to do with the clustering. Data are the 'chemical_blooms' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-347)What happens when the heat map is built from the raw table instead. A heat map of the same nine compound classes and the same seventy-eight samples, but with the y axis mapped to the sample name, which orders the rows alphabetically. The blocks visible in the previous figure are gone, because the row order now has nothing to do with the clustering. Data are the 'chemical_blooms' dataset used in UMD CHEM5725.</p>
</div>

#### concept check {-}

Using AK_tree from the first concept check, fill in the blank with the coordinate that puts the tiles in the tree's own tip order. Press Run.

<div class="webr-cell"><textarea class="webr-code">AK_tree %>%
  filter(isTip) %>%
  select(lake, y, Ca, Mg, Na, K) %>%
  pivot_longer(cols = c(Ca, Mg, Na, K), names_to = "element", values_to = "mg_per_L") %>%
  ggplot(aes(x = element, y = ____, fill = mg_per_L)) +
  geom_tile()</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="The y column is the vertical position ggtree assigned to each tip when it laid the tree out, so reusing it is what guarantees row one of the heat map is tip one of the tree. A lake name is just a label; mapping it to y sorts the rows alphabetically, and alphabetical order has nothing to do with chemistry.">
<p class="scq">Self-check: mapping y to lake instead of to y also draws a perfectly good-looking heat map. Why is that version wrong?</p>
<label><input type="radio"> Because lake names are text, and geom_tile needs a numeric axis</label>
<label><input type="radio"> Because the lake column is dropped when the clustering is run</label>
<label><input type="radio"> Because it orders the rows alphabetically, which has nothing to do with the order ggtree placed the tips in, so the tiles no longer line up with the tree</label>
</div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/8_hierarchical_clustering.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/8_hierarchical_clustering_flowchart.png" alt="Choosing a linkage and a cut. This decision flowchart starts from scaled data and ends at a value for the agglomeration_method argument of runMatrixAnalysis, then a check with a second linkage, then a value for the parameters argument that cuts the tree. Yellow boxes are questions about the data and green boxes are recommended settings or conclusions." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-348)Choosing a linkage and a cut. This decision flowchart starts from scaled data and ends at a value for the agglomeration_method argument of runMatrixAnalysis, then a check with a second linkage, then a value for the parameters argument that cuts the tree. Yellow boxes are questions about the data and green boxes are recommended settings or conclusions.</p>
</div>

Hierarchical clustering merges the two closest groups, again and again, until every sample is connected by one tree structure. **The linkage rule decides what "closest" means for a group**, and different rules build different trees from the same distances. **A tree is read across, not down** (assuming it's drawn with the root on the left and leaves on the right): how far out from the tips two paths meet shows how different two samples are, and adjacent tips are not necessarily similar. **Cutting the tree turns it into groups**: choosing a height as the basis for the cut lets the data drive how many clusters are created, whereas setting a number of groups will force the tree to be cut into that number of clusters.

:::

| Function or setting | What it does | What to set or watch |
|---|---|---|
| `runMatrixAnalysis(analysis = "hclust")` | builds the tree from the distances | `scale_variance = TRUE`, `agglomeration_method`, `parameters` |
| `agglomeration_method = "single"` | joins on the closest members | chains a continuum into a lopsided tree |
| `agglomeration_method = "complete"` | joins on the furthest members | compact groups |
| `agglomeration_method = "average"` | joins on the average distance | sits between single and complete |
| `agglomeration_method = "ward.D2"` | adds least spread within groups | compact groups of similar size |
| `parameters = c(height = 5)` | cuts at a height, adds a `cluster` column | the data decide how many groups |
| `parameters = c(n_clusters = 4)` | cuts into a set number of groups | always returns that number |
| `ggtree()` + `geom_tiplab()`, `geom_tippoint()` | draws the tree and labels the tips | `aes(label = lake)`, `aes(fill = park)`, `align = TRUE` |
| `geom_cut(height = 5)` or `geom_cut(k = 4)` | draws the cut on the tree | the same height as `parameters`, never `geom_vline()` |
| `filter(isTip)` + `aes(y = y)` in `geom_tile()` | heat map in the tree's tip order | same `scale_y_continuous(limits = ...)` as the tree, then `plot_grid()` |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/hierarchical_clustering/canyon/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/hierarchical_clustering/canyon/cover.png" alt="The Confluence cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/hierarchical_clustering/canyon/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Confluence</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Hierarchical clustering &middot; merge heights + cutting the tree + group summaries</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">You came down into the red canyon to survey its springs, and the flood season has come early. Climb the ladder to the high springs to learn which waters are kin, noting the height of every confluence as you pass, then come back down and read the shape of the land itself before the water climbs to meet you.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/hierarchical_clustering/temple/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/hierarchical_clustering/temple/cover.png" alt="The Register of the Gods cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/hierarchical_clustering/temple/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Register of the Gods</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Hierarchical clustering &middot; distances + cutting the tree + group summaries</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">The keeper of the temple is dead, and two registers died with him: which offering each shrine takes, and which god each shrine serves. Rebuild them both from the residues left in the vessels before the sun reaches its zenith, light the ring of fires at the altar, and cross the canopy bridge to carry the word.</div>
</div>
</div>
</div>

<hr>

## further reading {-}

- [annotating phylogenetic trees with ggtree](https://yulab-smu.top/treedata-book/chapter10.html). This free, book-length reference from the ggtree authors walks through annotating dendrograms and phylogenetic trees in R, explaining how to layer metadata, add tip labels, and customize themes, which makes it perfect for polishing the cluster plots we generated in this chapter.

- [hierarchical clustering in R](https://uc-r.github.io/hc_clustering). UC Business Analytics’ tutorial provides a gentle, R-focused walkthrough of agglomerative clustering, covering distance matrices, linkage choices, dendrogram interpretation, and cluster cutting with reproducible code examples. Note that this text uses base R instead of our in-class functions.

<!-- ## exercises {-} -->


<!-- For this set of exercises, please use `runMatrixAnalysis()` to run and visualize a hierarchical cluster analysis with each of the main datasets that we have worked with so far, except for NY_trees. This means: `algae_data` (which algae strains are most similar to each other?), `alaska_lake_data` (which lakes are most similar to each other?). and `solvents` (which solvents are most similar to each other?). It also means you should use the periodic table (which elements are most similar to each other?), though please don't use the whole periodic table, rather, use `periodic_table_subset`. Please also conduct a heirarchical clustering analysis for a dataset of your own choice that is not provided by phylochemistry. For each of these, create (i) a tree diagram that shows how the "samples" in each data set are related to each other based on the numerical data associated with them, (ii) a caption for each diagram, and (iii) describe, in two or so sentences, an interesting trend you see in the diagram. You can ignore columns that contain categorical data, or you can list those columns as "additional_analyte_info". -->

<!-- For this assignment, you may again find the `colnames()` function and square bracket-subsetting useful. It will list all or a subset of the column names in a dataset for you. For example: -->

<!-- ```{r} -->
<!-- colnames(solvents) -->

<!-- colnames(solvents)[1:3] -->

<!-- colnames(solvents)[c(1,5,7)] -->
<!-- ``` -->


# flat clustering {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/kmeans.png" alt="" width="100%" style="display: block; margin: auto;" />

Flat clustering uses the concept of distance between samples in variable space to assign each sample in a dataset to one group, either with k-means, which divides the samples into a chosen number (k) of clusters around cluster means, or with dbscan, which forms clusters from regions where samples are densely packed and labels samples in sparse regions as noise, after which the cluster labels can be summarized and joined to other data. This analysis can be used to answer questions such as "Which of k clusters does each sample belong to?", "At what value of k does adding another cluster stop substantially reducing the within-cluster variance?", or "Which samples does dbscan label as noise at these settings?"

<hr>

Do my samples fall into definable clusters? Sorting samples into groups is often the first step in making sense of a large set of measurements: fragments into kinds of meteorite, water samples into sources that share a chemistry, or plant extracts into chemotypes. Once samples have groups, those groups can be counted and summarized, compared with the statistical tests in the comparing groups chapter, or used to color an ordination plot such as a PCA. Some samples are interesting precisely because they fit no group at all. In the hierarchical clustering chapter we answered a related question by building a tree and then cutting it. This chapter sorts samples straight into groups without building a tree first, using two methods, k-means and dbscan, and shows how to decide how many groups to ask for and when a sample is better left out of every group.

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","tidyr","ggplot2","readr"], datasets: [{ name: "meteorite_fragments", url: "/phylochemistry/sample_data/meteorite_fragments.csv" }], setup: "suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(readr)})" };
</script>

## kmeans {-}

K-means is the first of the two methods. It sorts samples into however many clusters we ask for, placing each sample in the cluster whose center it sits closest to.

For the examples in this chapter we will use `meteorite_fragments`, which loads along with the rest of the course datasets. It describes 37 meteorite fragments recovered from four places where meteorite hunters search: the Atacama and Sahara deserts, the Nullarbor Plain in Australia, and the Antarctic ice fields. Each fragment was measured for its iron content (`iron_percent`), its density (`density_g_per_cm3`), and two more measurements we will come back to at the end of the chapter, `nickel_percent` and `silica_percent`. (These are simulated data, built with realistic values for each kind of meteorite.)


``` r
meteorite_fragments
## # A tibble: 37 × 6
##    fragment find_site         iron_percent density_g_per_cm3
##    <chr>    <chr>                    <dbl>             <dbl>
##  1 MF-01    Antarctic ice fi…         24.5              3.48
##  2 MF-02    Atacama Desert            23                3.45
##  3 MF-03    Antarctic ice fi…         37.5              4.08
##  4 MF-04    Nullarbor Plain           22.2              3.51
##  5 MF-05    Sahara Desert             85.8              7.8 
##  6 MF-06    Nullarbor Plain           19.6              3.39
##  7 MF-07    Nullarbor Plain           25                3.37
##  8 MF-08    Sahara Desert             89                7.83
##  9 MF-09    Sahara Desert             19.5              3.55
## 10 MF-10    Atacama Desert            91.9              7.67
## # ℹ 27 more rows
## # ℹ 2 more variables: nickel_percent <dbl>,
## #   silica_percent <dbl>
```

Before clustering anything, it is worth simply plotting two of the measurements against each other:


``` r
ggplot(meteorite_fragments, aes(x = iron_percent, y = density_g_per_cm3)) +
  geom_point(shape = 21, size = 4, fill = "grey70") +
  theme_classic() +
  labs(x = "iron (%)", y = "density (g/cm³)")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-375-1.png" alt="Iron content and density of 37 meteorite fragments. A scatter plot with iron content on the horizontal axis and density on the vertical axis; the points fall into three separate clumps, at low, middle and high iron content and density, with two points lying between the clumps." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-375)Iron content and density of 37 meteorite fragments. A scatter plot with iron content on the horizontal axis and density on the vertical axis; the points fall into three separate clumps, at low, middle and high iron content and density, with two points lying between the clumps.</p>
</div>

Three groups stand out right away, plus a couple of fragments that do not sit comfortably in any of them. K-means does formally what the eye just did. Let's try it using `runMatrixAnalysis`. We set `analysis = "kmeans"`, name the columns to cluster on, and give the number of clusters we want to the `parameters` argument as `n_clusters` (the same way we asked for a number of groups when cutting a tree in the hierarchical clustering chapter). Below we ask for three clusters, and the next section shows how to arrive at that number. (With `parameters` left out altogether, desktop R opens a small application for choosing the number of clusters with a slider. That application cannot run in a browser, so in a markdown document, in a WebR cell, or in an escape room, the number of clusters always has to be given explicitly.)


``` r
meteorite_clusters <- runMatrixAnalysis(
    data = meteorite_fragments,
    analysis = c("kmeans"),
    parameters = c(n_clusters = 3),
    columns_w_values_for_single_analyte = c("iron_percent", "density_g_per_cm3"),
    columns_w_sample_ID_info = c("fragment", "find_site")
)

meteorite_clusters
## # A tibble: 37 × 6
##    sample_unique_ID  fragment find_site cluster iron_percent
##    <chr>             <chr>    <chr>     <chr>          <dbl>
##  1 MF-01_Antarctic … MF-01    Antarcti… cluste…         24.5
##  2 MF-02_Atacama De… MF-02    Atacama … cluste…         23  
##  3 MF-03_Antarctic … MF-03    Antarcti… cluste…         37.5
##  4 MF-04_Nullarbor … MF-04    Nullarbo… cluste…         22.2
##  5 MF-05_Sahara Des… MF-05    Sahara D… cluste…         85.8
##  6 MF-06_Nullarbor … MF-06    Nullarbo… cluste…         19.6
##  7 MF-07_Nullarbor … MF-07    Nullarbo… cluste…         25  
##  8 MF-08_Sahara Des… MF-08    Sahara D… cluste…         89  
##  9 MF-09_Sahara Des… MF-09    Sahara D… cluste…         19.5
## 10 MF-10_Atacama De… MF-10    Atacama … cluste…         91.9
## # ℹ 27 more rows
## # ℹ 1 more variable: density_g_per_cm3 <dbl>
```

The output has one row per fragment: its ID columns, the `cluster` k-means assigned it to, and the two measurements it was clustered on. As in the previous chapters, `runMatrixAnalysis` scales each column before it clusters (`scale_variance = TRUE` is the default). That matters here: iron runs from about 20 to over 90 percent while density spans only about 3 to 8 g/cm³, so without scaling, the iron percentages would drive the clusters almost on their own. We can plot the results and color them according to the group that k-means suggested. We can also highlight groups using `geom_mark_ellipse`. Note that it is recommended to specify both `fill` and `label` for geom_mark_ellipse:


``` r
library(ggforce)
ggplot() +
  geom_point(
    data = meteorite_clusters,
    aes(x = iron_percent, y = density_g_per_cm3, fill = cluster), shape = 21, size = 4, alpha = 0.6
  ) +
  geom_mark_ellipse(
    data = meteorite_clusters,
    aes(x = iron_percent, y = density_g_per_cm3, label = cluster, fill = cluster), alpha = 0.2
  ) +
  theme_classic() +
  labs(x = "iron (%)", y = "density (g/cm³)") +
  scale_fill_manual(values = discrete_palette)
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-377-1.png" alt="The meteorite fragments colored by k-means cluster, with an ellipse drawn around each cluster. The three clumps from the previous plot are each one cluster; the two in-between fragments have each been placed in a neighboring cluster." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-377)The meteorite fragments colored by k-means cluster, with an ellipse drawn around each cluster. The three clumps from the previous plot are each one cluster; the two in-between fragments have each been placed in a neighboring cluster.</p>
</div>

The three clusters match three real kinds of meteorite. Stony meteorites are mostly silicate rock with a little metal mixed in, iron meteorites are almost solid iron-nickel metal (and so are more than twice as dense), and the rarer stony-iron meteorites are roughly half and half. Notice too what happened to the two fragments that sat between the clumps: k-means put each of them into a cluster anyway. K-means has no way to say "this one does not belong to any group", and that is one of the things the dbscan method below does differently.

#### concept check {-}

Fill in the blank with the analysis that sorts the fragments into a set number of clusters. Press Run.

<div class="webr-cell"><textarea class="webr-code">meteorite_clusters <- runMatrixAnalysis(
  data = meteorite_fragments,
  analysis = "____",
  parameters = c(n_clusters = 3),
  columns_w_values_for_single_analyte = c("iron_percent", "density_g_per_cm3"),
  columns_w_sample_ID_info = c("fragment", "find_site")
)

ggplot(meteorite_clusters, aes(x = iron_percent, y = density_g_per_cm3, fill = cluster)) +
  geom_point(shape = 21, size = 4) +
  theme_classic()</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Iron runs from about 20 to over 90 percent, while density spans only about 3 to 8 g/cm³. Without scaling, distances between fragments would be almost entirely differences in iron, so iron would decide the clusters on its own. Scaling puts both columns on an equal footing.">
<p class="scq">Self-check: runMatrixAnalysis scales each column before k-means runs. Why does that matter for these two columns?</p>
<label><input type="radio"> Scaling makes every cluster end up with the same number of fragments</label>
<label><input type="radio"> Iron spans a much wider range of numbers than density, so without scaling iron would decide the clusters almost on its own</label>
<label><input type="radio"> k-means cannot run on columns that contain decimal numbers</label>
</div>

<hr>

## choosing k {-}

Above we simply asserted that three clusters was the right number. How would we know? Fewer clusters are generally easier to interpret, but too few leave a lot of variance inside each cluster, so the goal is a balance between the two. The elbow method, illustrated in the image at the top of this chapter, is a way of finding that balance. In that image, the same points are clustered into one, two, three, and more clusters (panel **A**), the within-cluster variance is measured for each number of clusters (**B**), and those values are plotted against the number of clusters (**C**). The best balance sits at the "elbow", the point where the line bends most sharply (the point with the smallest angle theta). The elbow point indicates the number of clusters we can use to get the smallest within-cluster variance before diminishing returns set in. We can ask `runMatrixAnalysis` for the numbers it needs by setting `parameters = "elbow"`:


``` r
meteorite_elbow <- runMatrixAnalysis(
    data = meteorite_fragments,
    analysis = c("kmeans"),
    parameters = "elbow",
    columns_w_values_for_single_analyte = c("iron_percent", "density_g_per_cm3"),
    columns_w_sample_ID_info = c("fragment", "find_site")
)

meteorite_elbow
## # A tibble: 10 × 2
##        k within_cluster_variance
##    <int>                   <dbl>
##  1     1                  72    
##  2     2                  10.0  
##  3     3                   1.62 
##  4     4                   0.732
##  5     5                   0.367
##  6     6                   0.280
##  7     7                   0.218
##  8     8                   0.166
##  9     9                   0.141
## 10    10                   0.118
```

The elbow follows the same `scale_variance` setting as the clustering, so the elbow on the plot always belongs to the clusters that could then be requested by changing the `parameters` argument to `c(n_clusters = 3)`, or whatever number is chosen. This gives us one row for each number of clusters it tried: `k`, and the `within_cluster_variance` that number of clusters leaves behind. Notice that the within-cluster variance *always* falls as we add clusters. At the extreme, where every sample is its own cluster, there is no within-cluster variance left at all. What we are after is the bend:


``` r
ggplot(meteorite_elbow, aes(x = k, y = within_cluster_variance)) +
  geom_line() +
  geom_point(size = 3) +
  theme_classic() +
  labs(x = "number of clusters (k)", y = "within-cluster variance")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-379-1.png" alt="Elbow plot for the meteorite fragments. Within-cluster variance falls steeply from one to two to three clusters and then levels off, so the bend in the line is at three clusters." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-379)Elbow plot for the meteorite fragments. Within-cluster variance falls steeply from one to two to three clusters and then levels off, so the bend in the line is at three clusters.</p>
</div>

Reading left to right: going from one cluster to two, and from two to three, each buys a large reduction in within-cluster variance, and after that the returns collapse. The line has clearly flattened by three clusters, which is where the three we used above came from. Here the elbow is sharp, because the fragments really do come in three kinds. With real data it is often gentler, and then choosing k is a judgment call, not a calculation. It is an important skill to be able to recognize when the elbow is sharp (and so the number of groups is really a property of the data) and when it is gentle (and so the number of groups is largely a choice). Even a sharp elbow belongs to the columns that were clustered, not to the samples alone: the same samples clustered on a different set of measurements can bend just as sharply at a different number of groups, and both answers can be right.

By default `runMatrixAnalysis` tries every number of clusters from one up to ten. To try a different range, pass the maximum as a second value:


``` r
runMatrixAnalysis(
    data = meteorite_fragments,
    analysis = c("kmeans"),
    parameters = c("elbow", 6),
    columns_w_values_for_single_analyte = c("iron_percent", "density_g_per_cm3"),
    columns_w_sample_ID_info = c("fragment", "find_site")
)
```

#### concept check {-}

Fill in the blank so that runMatrixAnalysis returns the within-cluster variance for each number of clusters instead of the clusters themselves. Press Run and find the bend.

<div class="webr-cell"><textarea class="webr-code">meteorite_elbow <- runMatrixAnalysis(
  data = meteorite_fragments,
  analysis = "kmeans",
  parameters = "____",
  columns_w_values_for_single_analyte = c("iron_percent", "density_g_per_cm3"),
  columns_w_sample_ID_info = c("fragment", "find_site")
)

ggplot(meteorite_elbow, aes(x = k, y = within_cluster_variance)) +
  geom_line() +
  geom_point(size = 3) +
  theme_classic()</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Within-cluster variance always falls as clusters are added, and reaches zero when every sample is its own cluster, so the lowest value just points at the largest k tried. The useful number is where the line bends and adding clusters stops buying much: here, three.">
<p class="scq">Self-check: the within-cluster variance is lowest at k = 10. Why is 10 not the number of clusters to choose?</p>
<label><input type="radio"> Because runMatrixAnalysis cannot make more than six clusters</label>
<label><input type="radio"> Because an even number of clusters is never correct</label>
<label><input type="radio"> Because the variance always falls as clusters are added, so the lowest value says nothing; the bend, where extra clusters stop helping much, is what to read</label>
</div>

<hr>

## dbscan {-}

There is another method to define clusters that we call dbscan. In this method, not all points are necessarily assigned to a cluster, and we define clusters according to a set of parameters, instead of simply defining the number of clusters. dbscan grows a cluster outwards from points that have at least "k" neighbors within a "threshold" distance of them, and a point that is not close enough to any cluster is left unassigned. In interactive mode, `runMatrixAnalysis()` will again load an interactive means of selecting these two parameters. In the context of a markdown document, escape room, or sandbox, simply provide "k" and "threshold" to the `parameters` argument. Note that the threshold is measured on the scaled columns, not in percent or g/cm³:


``` r
meteorite_dbscan <- runMatrixAnalysis(
    data = meteorite_fragments,
    analysis = c("dbscan"),
    parameters = c(4, 0.3),
    columns_w_values_for_single_analyte = c("iron_percent", "density_g_per_cm3"),
    columns_w_sample_ID_info = c("fragment", "find_site")
)
```

We can make the plot in the same way, but please note that to get `geom_mark_ellipse` to omit the ellipse for NAs it needs data without NAs:


``` r
ggplot() +
  geom_point(
    data = meteorite_dbscan,
    aes(x = iron_percent, y = density_g_per_cm3, fill = cluster), shape = 21, size = 4, alpha = 0.6
  ) +
  geom_mark_ellipse(
    data = drop_na(meteorite_dbscan),
    aes(x = iron_percent, y = density_g_per_cm3, label = cluster, fill = cluster), alpha = 0.2
  ) +
  theme_classic() +
  labs(x = "iron (%)", y = "density (g/cm³)") +
  scale_fill_manual(values = discrete_palette)
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-382-1.png" alt="The meteorite fragments colored by dbscan cluster. The same three clumps form three clusters, but the two in-between fragments are left unassigned (NA) and have no ellipse." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-382)The meteorite fragments colored by dbscan cluster. The same three clumps form three clusters, but the two in-between fragments are left unassigned (NA) and have no ellipse.</p>
</div>

dbscan finds the same three groups, but this time the two in-between fragments are left out, with `NA` as their cluster. For a meteorite hunter that is the more useful answer: a fragment that fits none of the known kinds is exactly the one worth a closer look.

#### concept check {-}

Fill in the blank with the function that tests for missing values, so that only the fragments dbscan left unassigned are kept. Press Run.

<div class="webr-cell"><textarea class="webr-code">meteorite_dbscan <- runMatrixAnalysis(
  data = meteorite_fragments,
  analysis = "dbscan",
  parameters = c(4, 0.3),
  columns_w_values_for_single_analyte = c("iron_percent", "density_g_per_cm3"),
  columns_w_sample_ID_info = c("fragment", "find_site")
)

meteorite_dbscan %>%
  filter(____(cluster))</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="k-means has no way to leave a sample out: every fragment is assigned to whichever cluster center it is closest to, however poorly it fits. dbscan only grows clusters through points that have enough close neighbors, so a fragment sitting between the clumps is left as NA.">
<p class="scq">Self-check: k-means was run on the same two fragments earlier in the chapter. What did it do with them?</p>
<label><input type="radio"> It placed each of them in one of the three clusters anyway</label>
<label><input type="radio"> It left them unassigned, just as dbscan did</label>
<label><input type="radio"> It put the two of them together in a fourth cluster of their own</label>
</div>

<hr>

## summarize by cluster {-}

One more important point: when using k-means or dbscan, we can use the clusters as groupings for summary statistics. The simplest summary is a count: how many fragments ended up in each cluster? Group by the `cluster` column and use `n()`, which counts the rows in each group:


``` r
meteorite_dbscan %>%
  group_by(cluster) %>%
  summarize(n = n())
## # A tibble: 4 × 2
##   cluster       n
##   <chr>     <int>
## 1 cluster_1    14
## 2 cluster_2    12
## 3 cluster_3     9
## 4 <NA>          2
```

Each real cluster gets a row with its size, and the two fragments dbscan left unassigned are counted together in an `NA` row. A count like this is often the question itself: which kind of meteorite turned up most often, or how big is the largest group?

#### concept check {-}

Using meteorite_dbscan from the previous concept check, fill in the blank with the function that counts the rows in each group. Press Run.

<div class="webr-cell"><textarea class="webr-code">meteorite_dbscan %>%
  group_by(cluster) %>%
  summarize(n = ____())</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="dbscan gives the fragments it could not place a cluster of NA, and group_by treats NA as a group of its own, so the NA row counts the unassigned fragments. It is not a cluster, and it should not be read as a fourth kind of meteorite.">
<p class="scq">Self-check: what does the row with NA in the cluster column count?</p>
<label><input type="radio"> Fragments that were missing an iron or density measurement</label>
<label><input type="radio"> Fragments that dbscan did not assign to any cluster</label>
<label><input type="radio"> A fourth, smaller cluster that dbscan found</label>
</div>

<hr>

### joining data {-}

We can also ask how the two measurements we did *not* cluster on, nickel and silica, differ among the clusters. The clustering output only carries the ID columns and the columns we clustered on, so nickel and silica have to be brought back from `meteorite_fragments`. Combining two tables like this is called a join. `left_join(x, y, by = ...)` keeps every row of `x`, finds the row of `y` with the same value in the `by` column(s), and adds that row's other columns alongside. Each fragment has its own ID in the `fragment` column of both tables, so we match on that, and take only the two columns we need from `meteorite_fragments`:


``` r
meteorite_dbscan <- left_join(
  meteorite_dbscan,
  select(meteorite_fragments, fragment, nickel_percent, silica_percent),
  by = "fragment"
)
```

Selecting first matters: any column that is in both tables but not in `by` comes back twice, renamed with `.x` and `.y` endings, and code that refers to it by its old name stops working. Naming `by` is worth it too: left out, `left_join` matches on every column the two tables share, which is not always what was intended. (The networks chapter used `full_join()`, which works the same way but also keeps rows of `y` that have no match in `x`.) With nickel and silica back in place, we can summarize them by cluster:


``` r
meteorite_dbscan %>%
  select(cluster, nickel_percent, silica_percent) %>%
  pivot_longer(cols = c(2,3), names_to = "measurement", values_to = "percent") %>%
  drop_na() %>%
  group_by(cluster, measurement) -> meteorite_dbscan_clean

plot_2 <- ggplot() + 
  geom_col(
    data = summarize(
      meteorite_dbscan_clean,
      mean = mean(percent), sd = sd(percent)
    ),
    aes(x = mean, y = cluster, fill = cluster),
    color = "black", alpha = 0.6
  ) +
  geom_errorbar(
    data = summarize(
      meteorite_dbscan_clean,
      mean = mean(percent), sd = sd(percent)
    ),
    aes(y = cluster, xmin = mean-sd, xmax = mean+sd),
    color = "black", width = 0.2
  ) +
  facet_grid(.~measurement, scales = "free_x") + theme_bw() +
  theme(panel.spacing = unit(1.5, "lines")) +
  geom_jitter(
    data = meteorite_dbscan_clean,
    aes(x = percent, y = cluster, fill = cluster), width = 0, height = 0.05,
    shape = 21
  ) +
  labs(x = "percent") +
  scale_fill_manual(values = discrete_palette) 

plot_1 <- ggplot() +
  geom_point(
    data = meteorite_dbscan,
    aes(x = iron_percent, y = density_g_per_cm3, fill = cluster), shape = 21, size = 4, alpha = 0.6
  ) +
  geom_mark_ellipse(
    data = drop_na(meteorite_dbscan),
    aes(x = iron_percent, y = density_g_per_cm3, label = cluster, fill = cluster), alpha = 0.2
  ) +
  theme_classic() +
  labs(x = "iron (%)", y = "density (g/cm³)") +
  scale_fill_manual(values = discrete_palette)

plot_1 + plot_2
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-385-1.png" alt="Left: the meteorite fragments colored by dbscan cluster. Right: mean nickel and silica content in each cluster, shown as horizontal bars with the clusters on the vertical axis, with error bars showing one standard deviation and the individual fragments overlaid. Nickel rises and silica falls from the low-iron cluster to the high-iron cluster." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-385)Left: the meteorite fragments colored by dbscan cluster. Right: mean nickel and silica content in each cluster, shown as horizontal bars with the clusters on the vertical axis, with error bars showing one standard deviation and the individual fragments overlaid. Nickel rises and silica falls from the low-iron cluster to the high-iron cluster.</p>
</div>

The clusters were found from iron and density alone, yet they also separate cleanly on nickel and silica: the iron-rich cluster carries the most nickel (iron meteorites are an iron-nickel alloy) and almost no silica, while the stony cluster is the reverse. When a grouping found from some measurements also explains measurements it never saw, that is good evidence the groups are real rather than an artifact of the method.


#### concept check {-}

Fill in the blank with the column that identifies a fragment in both tables, so that each fragment's nickel content is matched up with its cluster. Press Run.

<div class="webr-cell"><textarea class="webr-code">meteorite_dbscan %>%
  select(fragment, cluster) %>%
  left_join(meteorite_fragments, by = "____") %>%
  select(fragment, cluster, nickel_percent)</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="The by argument names the column whose values must match for a row of one table to be paired with a row of the other. left_join keeps every row of the first table and brings across the other columns of the matching row in the second.">
<p class="scq">Self-check: what does the by argument tell left_join?</p>
<label><input type="radio"> Which column to use to match each row of the first table to a row of the second</label>
<label><input type="radio"> Which columns to bring across from the second table</label>
<label><input type="radio"> Which column to sort the joined table by</label>
</div>

<hr>

Finally, nothing limits clustering to two columns: any number of columns can be listed in `columns_w_values_for_single_analyte` and k-means and dbscan work exactly the same way. The only difficulty is drawing the result, since a scatter plot shows two measurements at a time. One common answer is to cluster on all of the columns and then color a principal components plot by cluster, using the PCA from the dimensional reduction chapter.

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/10_flat_clustering.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/10_flat_clustering_flowchart.png" alt="Choosing a flat clustering method. This decision flowchart starts from a set of samples to sort into groups and ends at a runMatrixAnalysis analysis and its parameters setting. Yellow boxes are questions about the samples and green boxes are recommended settings." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-386)Choosing a flat clustering method. This decision flowchart starts from a set of samples to sort into groups and ends at a runMatrixAnalysis analysis and its parameters setting. Yellow boxes are questions about the samples and green boxes are recommended settings.</p>
</div>

Flat clustering sorts samples straight into groups. **K-means** places every sample in the cluster whose center it sits closest to, so it needs the number of clusters determined ahead of time and can never leave a sample out of a cluster. **Dbscan** grows clusters outwards from points with enough close neighbors and can leave a sample that fits no cluster as `NA`. For k-means, plot the within-cluster variance against k and examine whether there is a bend in the plot (the elbow). A sharp elbow means the number of groups is a property of the data, and a gentle one means that the data are not obviously structured into clusters. Both methods scale the data first by default. Once samples have clusters, the `cluster` column works like any other grouping column.

:::

| Function or setting | What it does | What to vary |
|---|---|---|
| `runMatrixAnalysis(analysis = "kmeans", parameters = c(n_clusters = 3))` | sorts every sample into the number of clusters asked for | `n_clusters` |
| `analysis = "kmeans", parameters = "elbow"` | returns `k` and `within_cluster_variance` for one to ten clusters, for an elbow plot | `c("elbow", 6)` sets a different maximum |
| `analysis = "dbscan", parameters = c(4, 0.3)` | grows clusters from samples with at least k neighbors within a threshold distance, and leaves the rest as `NA` | k (the number of neighbors), then the threshold (measured on the scaled columns) |
| `columns_w_values_for_single_analyte` | names the columns to cluster on | any number of columns |
| `scale_variance` | scales each column before clustering (`TRUE` by default) | leave on when columns are in different units |
| `group_by(cluster) %>% summarize(n = n())` | counts the samples in each cluster (the `NA` row counts unassigned samples, not a cluster) | other summary statistics |
| `left_join(x, y, by = "fragment")` | brings back columns that were not clustered on | `by`, and `select()` the needed columns of `y` first |
| `geom_mark_ellipse(aes(fill = cluster, label = cluster))` | draws an ellipse around each cluster | use `drop_na()` on dbscan output to skip the `NA` samples |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/flat_clustering/waterfalls/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/flat_clustering/waterfalls/cover.png" alt="Where the Waters Divide cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/flat_clustering/waterfalls/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Where the Waters Divide</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Flat clustering &middot; k-means + choosing k + scaling</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">An order of alchemists bled a valley dry to feed their great sorting engine, and stole the stone that kept its springs sweet. Climb down through the failing waterworks, sort as its makers sorted to work the levers, and carry the Wellheart home before the flood closes over the engine floor.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/flat_clustering/heist/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/flat_clustering/heist/cover.png" alt="Nobody Works Alone cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/flat_clustering/heist/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Nobody Works Alone</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Flat clustering &middot; k-means, choosing k + scaling &middot; two players</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">Sixty robberies in three years, and nobody can say how many thieving crews are behind them. Play as a pair: one of you works the crime scenes, the other follows the stolen goods to their resellers. Your counts will not agree, and you will have to talk each other through to the end.</div>
</div>
</div>
</div>

<hr>

## further reading {-}

- [Visualizing K-Means Clustering](https://www.naftaliharris.com/blog/visualizing-k-means-clustering/). Naftali Harris's interactive page runs k-means one step at a time on a choice of point patterns, including ones where it fails, and lets the reader place the starting centers by hand to see how much the answer depends on them.

- [Visualizing DBSCAN Clustering](https://www.naftaliharris.com/blog/visualizing-dbscan-clustering/). The companion page for dbscan: set the neighbor count and the distance threshold, then watch clusters grow outwards from dense points and leave stragglers unassigned. The page invites a comparison with k-means on the same point patterns.

- [Clustering](https://doi.org/10.1038/nmeth.4299). Naomi Altman and Martin Krzywinski's short *Points of Significance* column in *Nature Methods* (2017) explains clustering for life scientists, built around a warning: a clustering method will find groups in data whether they are there or not.

- [K-means clustering with tidy data principles](https://www.tidymodels.org/learn/statistics/k-means/). A tidymodels tutorial that runs base R's `kmeans()` across a range of k and plots the total within-cluster sum of squares, the same elbow this chapter draws with `parameters = "elbow"`.

- [DBSCAN: Density-Based Clustering in R](https://www.datanovia.com/learn/machine-learning/clustering/dbscan). A worked R tutorial using the `dbscan` package, showing how the two parameters (`minPts` and `eps`) control which points form clusters and which are treated as noise.


<!-- ## exercises {-}

For this set of exercises, please use the dataset `hawaii_aquifers` or `tequila_chemistry`, available after you run `library(phylochemistry)`. Do the following:

1. Run a PCA analysis on the data set and plot the results. 

2. Create an ordination plot and identify one analyte that varies with Dim_1 and one analyte that varies with Dim_2 (these are your "variables of interest").

3. Run kmeans clustering on your PCA output. Create a set of clusters that seems to appropriately subdivide the data set.

4. Use the clusters defined by kmeans as groupings on which to run summary statistics for your two variables of interest.

5. Create a plot with three subpanels that shows: (i) the PCA analysis (colored by kmeans clusters), (ii) the ordination analysis, and (iii) the summary statistics for your two variables of interest within the kmeans groups. Please note that subpanel plots can be created by sending ggplots to their own objects and then adding those objects together. Please see the subsection in the data visualization chapter on subplots.

6. Run dbscan clustering on your PCA output. Create a set of clusters that seems to appropriately subdivide the data set.

7. Use the clusters defined by dbscan as groupings on which to run summary statistics for your two variables of interest.

8. Create a plot with three subpanels that shows: (i) the PCA analysis (colored by dbscan clusters), (ii) the ordination analysis, and (iii) the summary statistics for your two variables of interest within the dbscan groups. -->


<!-- 



* Question 1

Run a principal components analysis on the dataset. Use `na_replacement = "drop"` (so that variables with NA values are not included in the analysis) and generate clusters automatically using kmeans by setting `kmeans = "auto"`. Make scatter plot of the results. How many clusters does kmeans recommend? 



* Question 2

Modify your code from Question 1 so that only two clusters are generated. Plot the results. Use `geom_mark_ellipse` to highlight each cluster in your plot (note that the `fill` aesthetic is required to mark groups). Which varieties are put into each of the two clusters?



* Question 3

Use an ordination plot to determine what chemicals makes Chardonnay so different from the other varieties. To what class of compounds do these chemical belong?



* Question 4

Modify your code from Question 2 so that five clusters are generated. Plot the results. Use `geom_mark_ellipse` to highlight each cluster in your plot (note that the `fill` aesthetic is required to mark groups). Based on this plot, which grape variety undergoes the least amount of change, chemically speaking, between dry and well-watered conditions?



* Question 5

Run a heirarchical clustering analysis on the wine grapes data set, using kmeans to create five groups, and also continue using `na_replacement = "drop"`. Plot the results. Which grape variety undergoes the most change in terms of its chemistry between well-watered and dry conditions? (hint: remember that the x-axis shows the distances between nodes and tips, the y-axis is meaningless). Compare the method you used to compare sample shifts in question 4 (i.e. pca+kmeans) versus the method you used in this question (i.e. hclust+kmeans). Which do you is better? Would this change depending on the circumstances?



* Question 6

Google "Quercetin". What kind of compound is it? Use the clusters created by the heirarchical clustering analysis in question 5 as groups for which to calculate summary statistics. Calculate the mean and standard deviation of the concentration of Quercetin in each group. Plot the result using `geom_pointrange` and adjust axis font sizes so that they are in good proportion with the size of the plot. Also specify a theme (for example, `theme_classic()`).

Does one cluster have a large amount of variation in Quercetin abundance? Why do you think this might be?



* Question 7

Use `cowplot::plot_grid` to display your plots from questions 4 and 5 next to each other.



* Challenge (optional)

Use cowplot to display your plots from questions 4, 5, and 6 alongside each other. **Make your combined plot as attractive as possible!** Use each of the following:

`align = TRUE` inside `geom_tiplab()`

`nrow = 1` inside `plot_grid()`

`rel_widths = <your_choice>` inside `plot_grid()`

`name = <your_choice>` inside `scale_*_*`

`label = cluster` inside `geom_mark_ellipse()`

`breaks = <your_choice>` inside `scale_x_continuous()` or `scale_y_continuous()` (as an example, `breaks = seq(0,10,1)`)

Also, consider using:

`guides(fill = "none", color = "none")`

Install the RColorBrewer package, and use one of its color schemes. As an example with the color scheme `Set1`:

`scale_fill_brewer(palette = "Set1", na.value = "grey")`

`scale_color_brewer(palette = "Set1", na.value = "grey")`

Save your plot as a png using `ggsave()`.



Maybe something like this:

{r fig.align='center', echo=FALSE, include=identical(knitr:::pandoc_to(), 'html'), results="markup"}
knitr:::include_graphics('https://thebustalab.github.io/integrated_bioanalytics/images/Ex6Challenge.png', dpi = NA)
 -->

<!-- end -->

<!-- start comparing means -->


# dimensional reduction {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/dimensionality.png" alt="" width="100%" style="display: block; margin: auto;" />

Dimensional reduction uses the concept of a small number of new axes to represent a dataset with many variables in two or three dimensions, either as principal components, which are linear combinations of the original variables ordered by the variance they explain (PCA), or as nonlinear embeddings that preserve each sample's nearest neighbors (UMAP and t-SNE). This analysis can be used to answer questions such as "Which variables contribute most to the first two principal components?" (PCA), "What fraction of the total variance do the first two principal components explain?" (PCA), or "Which samples are nearest neighbors when all of the variables are considered?" (UMAP and t-SNE).

<hr>

In the previous chapters, we explored data sets by plotting a few variables at a time and looking for trends by eye. That stops working once a data set has more variables than can sensibly be plotted: thirteen chemical measurements on every Alaskan lake, eleven on every bottle of wine, or the long list of numbers a language model uses to describe a single piece of text. Dimensionality reduction condenses those many variables into a few new axes, and plotting the first two places samples with similar profiles near each other. It answers questions such as "which samples resemble each other across all of the variables at once?" and, with principal components analysis (PCA), "which variables are driving the differences among the samples, and which are correlated?" PCA plots of this kind are a standard first look at any data set with many measurements per sample, and later in the book they return in the language model chapters, where PCA turns text and protein embeddings into a map. In this course, we will conduct dimensionality reduction using `runMatrixAnalysis()`, a function that comes with the phylochemistry package.

Matrix analyses can be a bit tricky to set up. There are two things that we can do to help us with this: (i) we will use a template for `runMatrixAnalysis()` (see below) and (ii) it is *critical* that we think about our data in terms of **samples** and **analytes**. Let's consider our Alaska lakes data set:


``` r
alaska_lake_data
## # A tibble: 220 × 7
##    lake              park  water_temp    pH element mg_per_L
##    <chr>             <chr>      <dbl> <dbl> <chr>      <dbl>
##  1 Devil_Mountain_L… BELA        6.46  7.69 C          3.4  
##  2 Devil_Mountain_L… BELA        6.46  7.69 N          0.028
##  3 Devil_Mountain_L… BELA        6.46  7.69 P          0    
##  4 Devil_Mountain_L… BELA        6.46  7.69 Cl        10.4  
##  5 Devil_Mountain_L… BELA        6.46  7.69 S          0.62 
##  6 Devil_Mountain_L… BELA        6.46  7.69 F          0.04 
##  7 Devil_Mountain_L… BELA        6.46  7.69 Br         0.02 
##  8 Devil_Mountain_L… BELA        6.46  7.69 Na         8.92 
##  9 Devil_Mountain_L… BELA        6.46  7.69 K          1.2  
## 10 Devil_Mountain_L… BELA        6.46  7.69 Ca         5.73 
## # ℹ 210 more rows
## # ℹ 1 more variable: element_type <chr>
```

We can see that this dataset consists of measurements of various *analytes* (i.e. several chemical elements, as well as water_temp, and pH), in different *samples* (i.e. lakes). We need to tell the `runMatrixAnalysis()` function how each column relates to this samples and analytes structure.

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","tidyr","ggplot2","readr"], datasets: [{ name: "alaska_lake_data", url: "/phylochemistry/sample_data/alaska_lake_data.csv" }], setup: "suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(readr)}); alaska_lake_data_wide <- tidyr::pivot_wider(dplyr::select(alaska_lake_data, -element_type), names_from = 'element', values_from = 'mg_per_L')" };
</script>

## pca {-}

"Which analytes are driving differences among my samples?"
"Which analytes in my data set are correlated?"

### theory {-}

PCA looks at all the variance in a high dimensional data set and chooses new axes within that data set that align with the directions containing highest variance. These new axes are called principal components. Let's look at an example:

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/PCA.png" alt="Principal component rotation illustrated. The bold axes denote the new principal components that capture the largest variance directions, enabling us to describe complex data with fewer coordinates." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-423)Principal component rotation illustrated. The bold axes denote the new principal components that capture the largest variance directions, enabling us to describe complex data with fewer coordinates.</p>
</div>

In the example above, the three dimensional space can be reduced to a two dimensional space with the principal components analysis. New axes (principal components) are selected (bold arrows on left) that become the x and y axes in the principal components space (right).

We can run and visualize principal components analyses using the `runMatrixAnalysis()` function as in the example below. As the output shows, the command provides the sample_IDs, sample information, then the coordinates for each sample in the 2D projection (the "PCA plot") and the raw data, in case further processing is needed.


``` r

alaska_lake_data_wide <- pivot_wider(alaska_lake_data[,1:6], names_from = "element", values_from = "mg_per_L")
alaska_lake_data_wide
## # A tibble: 20 × 15
##    lake      park  water_temp    pH     C     N     P     Cl
##    <chr>     <chr>      <dbl> <dbl> <dbl> <dbl> <dbl>  <dbl>
##  1 Devil_Mo… BELA        6.46  7.69   3.4 0.028 0      10.4 
##  2 Imuruk_L… BELA       17.4   6.44   4.7 0.013 0       1.18
##  3 Kuzitrin… BELA        8.06  7.45   2   0     0       0.67
##  4 Lava_Lake BELA       20.2   7.42   8.3 0.017 0.001   2.53
##  5 North_Ki… BELA       11.3   8.04   4.3 0.037 0.001 337.  
##  6 White_Fi… BELA       12.0   7.82  12.3 0.034 0.006 105.  
##  7 Iniakuk_… GAAR        9.1   7.01   3.3 0.141 0       0.22
##  8 Kurupa_L… GAAR        9.3   7.03   2.1 0.043 0       0.13
##  9 Lake_Mat… GAAR       10.2   6.95   5.1 0     0       1.25
## 10 Lake_Sel… GAAR       15.1   7.15   4.2 0.107 0       0.11
## 11 Nutavukt… GAAR       17.6   6.88   4.5 0     0.001   0.18
## 12 Summit_L… GAAR       11.9   6.45   2.4 0     0.001   0.08
## 13 Takahula… GAAR        9.9   6.88   2.7 0.014 0       0.23
## 14 Walker_L… GAAR       15.3   7.22   1.3 0.19  0.001   0.19
## 15 Wild_Lake GAAR        5.5   6.98   6.5 0.13  0.001   0.31
## 16 Desperat… NOAT        2.95  6.34   2.1 0.005 0       0.2 
## 17 Feniak_L… NOAT        4.51  7.24   1.8 0     0       0.21
## 18 Lake_Kan… NOAT        5.36  6.56   8.5 0.005 0       0.55
## 19 Lake_Nar… NOAT       18.3   7.31   5.8 0     0       0.76
## 20 Okoklik_… NOAT        6.46  6.87   7.8 0     0       0.76
## # ℹ 7 more variables: S <dbl>, F <dbl>, Br <dbl>, Na <dbl>,
## #   K <dbl>, Ca <dbl>, Mg <dbl>

AK_lakes_pca <- runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = "pca",
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
)
head(AK_lakes_pca)
## # A tibble: 6 × 18
##   sample_unique_ID      lake  park   Dim_1  Dim_2 water_temp
##   <chr>                 <chr> <chr>  <dbl>  <dbl>      <dbl>
## 1 Devil_Mountain_Lake_… Devi… BELA   0.229 -0.861       6.46
## 2 Imuruk_Lake_BELA      Imur… BELA  -1.17  -1.62       17.4 
## 3 Kuzitrin_Lake_BELA    Kuzi… BELA  -0.918 -1.15        8.06
## 4 Lava_Lake_BELA        Lava… BELA   0.219 -1.60       20.2 
## 5 North_Killeak_Lake_B… Nort… BELA   9.46   0.450      11.3 
## 6 White_Fish_Lake_BELA  Whit… BELA   4.17  -0.972      12.0 
## # ℹ 12 more variables: pH <dbl>, C <dbl>, N <dbl>, P <dbl>,
## #   Cl <dbl>, S <dbl>, F <dbl>, Br <dbl>, Na <dbl>,
## #   K <dbl>, Ca <dbl>, Mg <dbl>
```

Note that `runMatrixAnalysis()` scales every analyte before running the PCA (the reasons are covered in the distances and scaling chapter). Scaling matters here too: without it, the first principal component of the Alaska data explains 95% of the variance and is almost entirely chloride, simply because chloride is measured in the largest numbers.

Let's plot the 2D projection of the Alaska lakes data:


``` r
library(ggrepel)
ggplot(data = AK_lakes_pca, aes(x = Dim_1, y = Dim_2)) +
  geom_point(aes(fill = park), shape = 21, size = 4, alpha = 0.8) +
  geom_label_repel(aes(label = lake), alpha = 0.5) +
  theme_classic()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-425-1.png" alt="Alaskan lakes separated by their water chemistry. A scatter plot of principal component analysis (PCA) scores, with the first principal component (Dim_1) on the x-axis and the second (Dim_2) on the y-axis. Each point is one lake, fill color shows the national park the lake is in, and labels give the lake names. Lakes that sit close together have similar chemistry across all thirteen measured variables. Data are from the alaska_lake_data dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-425)Alaskan lakes separated by their water chemistry. A scatter plot of principal component analysis (PCA) scores, with the first principal component (Dim_1) on the x-axis and the second (Dim_2) on the y-axis. Each point is one lake, fill color shows the national park the lake is in, and labels give the lake names. Lakes that sit close together have similar chemistry across all thirteen measured variables. Data are from the alaska_lake_data dataset used in UMD CHEM5725.</p>
</div>

Great! In this plot we can see that White Fish Lake and North Killeak Lake, both in BELA park, are quite different from the other parks (they are separated from the others along dimension 1, i.e. the first principal component). At the same time, Wild Lake, Iniakuk Lake, Walker Lake, and several other lakes in GAAR park are different from all the others (they are separated from the others along dimension 2, i.e. the second principal component).

Important question: what makes the lakes listed above different from the others? Clearly some aspect of their chemistry, since that's the data that this analysis is built upon, but how do we determine which analyte(s) are driving the differences among the lakes that we see in the PCA plot?

#### concept check {-}

Fill in the blank with the analysis that returns the PCA scores for each lake. Press Run.

<div class="webr-cell"><textarea class="webr-code">AK_lakes_pca <- runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = "____",
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
)

ggplot(AK_lakes_pca, aes(x = Dim_1, y = Dim_2, fill = park)) +
  geom_point(shape = 21, size = 4) +
  theme_classic()</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Each axis of a PCA plot is a combination of all the analytes, chosen to capture as much of the variance as possible. Two lakes sitting far out on Dim_1 differ from the rest in whatever combination of analytes makes up the first principal component. The plot says nothing about geography, and which analytes are responsible has to be read from the ordination, covered next.">
<p class="scq">Self-check: two BELA lakes sit far to the right of all the others along Dim_1. What does that tell you?</p>
<label><input type="radio"> Those two lakes are geographically far from the other lakes</label>
<label><input type="radio"> Their chemistry differs from the other lakes in the combination of analytes that makes up the first principal component</label>
<label><input type="radio"> Those two lakes have higher values for every analyte that was measured</label>
</div>

<hr>

### ordination plots {-}

Let's look at how to access the information about which analytes are major contributors to each principal component. This is important because it reveals which analytes are associated with particular dimensions, and by extension, which analytes are associated with (and are markers for) particular groups in the PCA plot. This can be determined using an ordination plot. Let's look at an example. We can obtain the ordination plot information using `runMatrixAnalysis()` with `analysis = "pca_ord"`:


``` r
AK_lakes_pca_ord <- runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = c("pca_ord"),
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
)
head(AK_lakes_pca_ord)
## # A tibble: 6 × 3
##   analyte      Dim_1   Dim_2
##   <chr>        <dbl>   <dbl>
## 1 water_temp 0.0750  -0.261 
## 2 pH         0.686    0.0185
## 3 C          0.290   -0.242 
## 4 N          0.00435  0.714 
## 5 P          0.473   -0.0796
## 6 Cl         0.953    0.0148
```

We can now visualize the ordination plot using our standard ggplot plotting techniques. Note the use of `geom_label_repel()` and `filter()` to label certain segments in the ordination plot. Using `geom_label_repel()` is not required; the built-in `geom_label()` works too, but `geom_label_repel()` can make labeling the segments easier.


``` r
library(ggforce)
ggplot(AK_lakes_pca_ord) +
  geom_segment(aes(x = 0, y = 0, xend = Dim_1, yend = Dim_2, color = analyte), size = 1) +
  geom_circle(aes(x0 = 0, y0 = 0, r = 1)) +
  geom_label_repel(
    data = filter(AK_lakes_pca_ord, Dim_1 > 0.9, Dim_2 < 0.1, Dim_2 > -0.1),
    aes(x = Dim_1, y = Dim_2, label = analyte), xlim = c(1,1.5)
  ) +
  geom_label_repel(
    data = filter(AK_lakes_pca_ord, Dim_2 > 0.5),
    aes(x = Dim_1, y = Dim_2, label = analyte), direction = "y", ylim = c(1,1.5)
  ) +
  coord_fixed(xlim = c(-1,1.5), ylim = c(-1,1.5)) +
  labs(x = "Dim_1", y = "Dim_2") +
  theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-427-1.png" alt="Which analytes drive each principal component of the Alaskan lake chemistry. An ordination (loadings) plot, with each analyte drawn as a segment from the origin to its loading on the first principal component (Dim_1, x-axis) and the second (Dim_2, y-axis). Segment color identifies the analyte, the black circle has a radius of one, and labels mark the analytes that load most strongly on each component. Data are from the alaska_lake_data dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-427)Which analytes drive each principal component of the Alaskan lake chemistry. An ordination (loadings) plot, with each analyte drawn as a segment from the origin to its loading on the first principal component (Dim_1, x-axis) and the second (Dim_2, y-axis). Segment color identifies the analyte, the black circle has a radius of one, and labels mark the analytes that load most strongly on each component. Data are from the alaska_lake_data dataset used in UMD CHEM5725.</p>
</div>

Great! Here is how to read the ordination plot:

1. When considering one analyte's vector: the vector's projected value on an axis shows how much its variance is aligned with that principal component.

2. When considering two analyte vectors: the angle between two vectors indicates how correlated those two variables are. If they point in the same direction, they are highly correlated. If they meet each other at 90 degrees, they are not very correlated. If they meet at ~180 degrees, they are negatively correlated. For example, if one analyte sits at 0.9 on dimension 2 and another at -0.9 on dimension 2, and both sit near 0 on dimension 1, those two analytes are strongly negatively correlated. This reading is most reliable for vectors that reach close to the circle; a short vector is poorly described by these two dimensions.

With the ordination plot above, we can now see that the abundances of K, Cl, Br, and Na are the major contributors of variance to the first principal component (or the first dimension). The abundances of these elements are what make White Fish Lake and North Killeak Lake different from the other lakes. We can also see that the abundances of N, S, and Ca are the major contributors to variance in the second dimension, which means that these elements are what set Wild Lake, Iniakuk Lake, Walker Lake, and several other lakes in GAAR park apart from the rest of the lakes in the data set.

Reading the plot by eye works well for a handful of analytes, but the ordination data can also be sorted directly. One detail matters when doing so: a loading of -0.95 is just as strong as a loading of 0.95. It simply points the other way. So to rank analytes by how much they contribute to a component, sort by the absolute value of the loading with `abs()`:


``` r
AK_lakes_pca_ord %>%
  arrange(desc(abs(Dim_1)))
## # A tibble: 13 × 3
##    analyte       Dim_1    Dim_2
##    <chr>         <dbl>    <dbl>
##  1 K           0.961    0.0469 
##  2 Na          0.956    0.0133 
##  3 Cl          0.953    0.0148 
##  4 Br          0.947    0.00545
##  5 F           0.887   -0.303  
##  6 Mg          0.855    0.412  
##  7 pH          0.686    0.0185 
##  8 P           0.473   -0.0796 
##  9 C           0.290   -0.242  
## 10 S          -0.224    0.853  
## 11 Ca          0.174    0.814  
## 12 water_temp  0.0750  -0.261  
## 13 N           0.00435  0.714
```

The analytes at the top of this list are the main drivers of the first principal component. Sorting by `abs(Dim_2)` instead gives the drivers of the second.

It is slightly easier to see how the two plots relate if we look at an overlay of them, which is often called a "biplot":


``` r
ggplot() +
  geom_point(
    data = AK_lakes_pca, 
    aes(x = Dim_1, y = Dim_2, fill = park), shape = 21, size = 4, alpha = 0.8
  ) +
  geom_segment(
    data = AK_lakes_pca_ord,
    aes(x = 0, y = 0, xend = Dim_1, yend = Dim_2, color = analyte),
    size = 1
  ) +
  scale_color_manual(values = discrete_palette) +
  theme_classic()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-429-1.png" alt="Alaskan lake scores and analyte loadings on shared axes. A PCA biplot, with the first principal component (Dim_1) on the x-axis and the second (Dim_2) on the y-axis. Each point is one lake, filled by the national park it is in, and each colored segment is one analyte, drawn from the origin to its loading on the two components. Data are from the alaska_lake_data dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-429)Alaskan lake scores and analyte loadings on shared axes. A PCA biplot, with the first principal component (Dim_1) on the x-axis and the second (Dim_2) on the y-axis. Each point is one lake, filled by the national park it is in, and each colored segment is one analyte, drawn from the origin to its loading on the two components. Data are from the alaska_lake_data dataset used in UMD CHEM5725.</p>
</div>

Note that ordination data need not be plotted as a circular layout of segments. Sometimes it is much easier to plot (and interpret!) alternatives:


``` r
AK_lakes_pca_ord %>%
  ggplot(aes(x = Dim_1, y = analyte)) +
    geom_point(aes(fill = analyte), shape = 22, size = 3) +
    scale_fill_manual(values = discrete_palette) +
    theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-430-1.png" alt="Loadings of each analyte on the first principal component of the Alaskan lake chemistry. A dot plot, with the loading on the first principal component (Dim_1) on the x-axis and the analyte on the y-axis. Each square is one analyte, filled by analyte. Analytes far from zero in either direction contribute most to the first component. Data are from the alaska_lake_data dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-430)Loadings of each analyte on the first principal component of the Alaskan lake chemistry. A dot plot, with the loading on the first principal component (Dim_1) on the x-axis and the analyte on the y-axis. Each square is one analyte, filled by analyte. Analytes far from zero in either direction contribute most to the first component. Data are from the alaska_lake_data dataset used in UMD CHEM5725.</p>
</div>

#### concept check {-}

Fill in the blank with the function that ranks the analytes by the size of their loading, ignoring whether it is positive or negative. Press Run.

<div class="webr-cell"><textarea class="webr-code">AK_lakes_pca_ord <- runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = "pca_ord",
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
)

AK_lakes_pca_ord %>%
  arrange(desc(____(Dim_2)))</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Sorting by abs(Dim_2) puts S (0.85), Ca (0.81) and N (0.71) at the top, so those three analytes drive the second principal component. The analytes at the top of the first component's list, such as K and Na, sit almost exactly on zero for Dim_2.">
<p class="scq">Self-check: which analytes are the main drivers of the second principal component?</p>
<label><input type="radio"> K, Na and Cl</label>
<label><input type="radio"> water_temp and pH</label>
<label><input type="radio"> S, Ca and N</label>
</div>

<hr>

### principal components {-}

We also can access information about how much of the variance in the data set is explained by each principal component, and we can plot that using ggplot:


``` r
AK_lakes_pca_dim <- runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = c("pca_dim"),
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
)
head(AK_lakes_pca_dim)
## # A tibble: 6 × 2
##   principal_component percent_variance_explained
##                 <dbl>                      <dbl>
## 1                   1                      48.8 
## 2                   2                      18.6 
## 3                   3                      11.6 
## 4                   4                       7.88
## 5                   5                       4.68
## 6                   6                       3.33

ggplot(
  data = AK_lakes_pca_dim, 
  aes(x = principal_component, y = percent_variance_explained)
) +
  geom_line() +
  geom_point() +
  theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-431-1.png" alt="How much of the variance in the Alaskan lake chemistry each principal component explains. A line plot (often called a scree plot), with the principal component number on the x-axis and the percentage of the total variance that component explains on the y-axis. Each point is one principal component. Data are from the alaska_lake_data dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-431)How much of the variance in the Alaskan lake chemistry each principal component explains. A line plot (often called a scree plot), with the principal component number on the x-axis and the percentage of the total variance that component explains on the y-axis. Each point is one principal component. Data are from the alaska_lake_data dataset used in UMD CHEM5725.</p>
</div>

Cool! We can see that the first principal component retains nearly 50% of the variance in the original dataset, while the second dimension contains only about 20%. We can derive an important notion about PCA visualization from this: the scales on the two axes need to be the same for distances between points in the x and y directions to be comparable. This can be accomplished by adding `coord_fixed()` to a ggplot.

To pull out the value for a single component, filter the table to that component:


``` r
filter(AK_lakes_pca_dim, principal_component == 1)
## # A tibble: 1 × 2
##   principal_component percent_variance_explained
##                 <dbl>                      <dbl>
## 1                   1                       48.8
```

#### concept check {-}

Fill in the blank with the analysis that reports how much of the variance each principal component explains. Press Run.

<div class="webr-cell"><textarea class="webr-code">AK_lakes_pca_dim <- runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = "____",
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
)

filter(AK_lakes_pca_dim, principal_component %in% c(1, 2))</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="The first component explains about 49% of the variance and the second about 19%, so a given spread along Dim_1 represents far more of the differences among the lakes than the same spread along Dim_2. If ggplot stretches the two axes to different scales, a separation along Dim_2 can look as large as one along Dim_1. coord_fixed() keeps one unit the same length on both axes, so distances in the plot can be compared in any direction.">
<p class="scq">Self-check: the first component explains about 49% of the variance and the second about 19%. Why add coord_fixed() when plotting the scores?</p>
<label><input type="radio"> So that a distance along Dim_2 is drawn at the same scale as a distance along Dim_1, and separations in the two directions can be compared fairly</label>
<label><input type="radio"> So that the second principal component explains as much variance as the first</label>
<label><input type="radio"> Because ggplot cannot draw principal component scores without it</label>
</div>

<hr>

### pcaVisualizer {-}

Static plots are great for reporting, but exploring PCA interactively can make it easier to understand the relationships between samples and analytes. The phylochemistry package provides an interactive app helper called `pcaVisualizer()` that wraps `runMatrixAnalysis()` and assembles a dashboard with coordinated plots.

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/pca_visualizer.png" alt="Screenshot of the `pcaVisualizer()` dashboard showing the linked scores plot, loadings plot, and heatmap panels used to explore PCA interactively." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-433)Screenshot of the `pcaVisualizer()` dashboard showing the linked scores plot, loadings plot, and heatmap panels used to explore PCA interactively.</p>
</div>

The function takes three key arguments:

* `data`: a data frame that contains both the sample identifiers and the numeric analyte columns.
* `columns_w_sample_ID_info`: the column names that identify each sample (for example `c("lake", "park")`).
* `columns_w_values_for_single_analyte`: the numeric columns that should be analyzed (for example `colnames(alaska_lake_data_wide)[3:15]`).

To launch the app for the Alaska lakes example:


``` r
pcaVisualizer(
  data = alaska_lake_data_wide,
  columns_w_sample_ID_info = c("lake", "park"),
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15]
)
```

This opens a browser window (or RStudio viewer) with three linked panels. Because it is an interactive app, `pcaVisualizer()` needs R running on a computer and does not run in the browser cells on this page:

* **PCA Plot** – the familiar scores plot. Use the sidebar dropdowns to map any sample ID column to color or shape; the app reuses the `discrete_palette` defined earlier so colors stay consistent with the rest of this chapter.
* **Ordination Plot** – the loadings plot. Adjust the *Filter ordination plot* slider to hide vectors whose combined PC1/PC2 loading magnitude falls below a chosen threshold, making it easier to focus on the analytes that matter.
* **Analyte Abundance Heatmap** – a scaled (z-scored) heatmap for the analytes that pass the loading filter. Rows can be ordered by Dim_1 or Dim_2 so the heatmap aligns with whichever direction of separation matters in the scores plot.

Because `pcaVisualizer()` calls `runMatrixAnalysis()` under the hood, any transformations performed on the data before launching the app (scaling, filtering, subsetting) carry through automatically. Use it as a quick sanity check while refining preprocessing steps, and once the preprocessing is settled, reproduce the final view with scripted ggplot code for publication-quality figures.

## umap and tsne {-}

"How do non-linear dimensionality reduction techniques reveal hidden structure in my data?"
"Can I identify clusters or subtle gradients in my dataset that might be missed by PCA?"

UMAP (Uniform Manifold Approximation and Projection) is a non-linear dimensionality reduction technique that, unlike PCA, can capture both local and global data structure. It is especially useful when the data might have clusters or manifold structures that aren’t well-represented by linear combinations of features. Think of UMAP as a technique that "unwinds" a dataset, rather than projecting it onto a plane. Compared with PCA, UMAP often reveals tighter clusters and curved trajectories because it optimizes neighborhood relationships rather than a straight-line variance objective. That flexibility is powerful, but it comes with trade-offs: UMAP axes have no direct numerical interpretation, results depend on hyperparameters such as `n_neighbors` and `min_dist`, and the algorithm is stochastic, so repeated runs can vary slightly. PCA, in contrast, is deterministic and easier to interpret because each principal component is a weighted combination of the original variables, but it may miss nonlinear structure that UMAP highlights.

We will work here with the `wine_quality` dataset. Our wine quality dataset doesn’t come with unique sample identifiers, which are essential for any matrix analysis. We can create these identifiers by adding a new column called ID to our data frame. The code below demonstrates how to do this:


``` r
wine_quality$ID <- seq(1, dim(wine_quality)[1], 1)
```

In this command, the dollar sign ($) is used to access (or create) the ID column within the wine_quality data frame. The seq() function generates a sequence of numbers starting at 1 and ending at the number of rows in the dataset (given by dim(wine_quality)[1]), with an increment of 1. This way, every sample is uniquely identified.

Before starting with non-linear techniques, it can be helpful to see how a linear method like PCA clusters our samples. We run the analysis using runMatrixAnalysis(), specifying the relevant columns that contain our continuous variables (columns 4 to 14), and passing our sample identifier along with additional information such as wine type, quality_score, and quality_category.


``` r
library(viridis)
wq <- runMatrixAnalysis(
  data = wine_quality,
  analysis = "pca",
  columns_w_values_for_single_analyte = colnames(wine_quality)[4:14],
  columns_w_sample_ID_info = c("ID", "type", "quality_score", "quality_category")
)
wq %>%
  arrange(quality_score) %>%
  ggplot(aes(x = Dim_1, y = Dim_2)) +
  geom_point(size = 3, aes(shape = type, fill = quality_score)) +
  scale_shape_manual(values = c(21, 22)) +
  scale_fill_viridis() +
  theme_classic()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-436-1.png" alt="Red and white wines separated by their chemistry, using a linear method. A scatter plot of PCA scores, with the first principal component (Dim_1) on the x-axis and the second (Dim_2) on the y-axis. Each point is one wine, point shape shows whether it is red or white, and fill color shows its sensory quality score. Data are from the wine_quality dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-436)Red and white wines separated by their chemistry, using a linear method. A scatter plot of PCA scores, with the first principal component (Dim_1) on the x-axis and the second (Dim_2) on the y-axis. Each point is one wine, point shape shows whether it is red or white, and fill color shows its sensory quality score. Data are from the wine_quality dataset used in UMD CHEM5725.</p>
</div>

In this PCA plot, each point represents a wine sample, with its position determined by the first two principal components. We’re using quality_score to fill the points with color, and different shapes to distinguish the wine type. This serves as a baseline for comparing how non-linear methods handle our data.

We can perform UMAP on the wine quality dataset just as easily as PCA. The code below shows how to run UMAP using runMatrixAnalysis():



``` r
runMatrixAnalysis(
  data = wine_quality,
  analysis = "umap",
  columns_w_values_for_single_analyte = colnames(wine_quality)[4:14],
  columns_w_sample_ID_info = c("ID", "type", "quality_score", "quality_category")
) %>%
  arrange(quality_score) %>%
  ggplot(aes(x = Dim_1, y = Dim_2)) +
  geom_point(size = 3, aes(shape = type, fill = quality_score)) +
  scale_shape_manual(values = c(21, 22)) +
  scale_fill_viridis() +
  theme_classic()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-437-1.png" alt="Red and white wines separated by their chemistry, using a non-linear method. A scatter plot of a UMAP (uniform manifold approximation and projection) embedding, with the first UMAP dimension (Dim_1) on the x-axis and the second (Dim_2) on the y-axis; the axes have no units and no direct chemical meaning. Each point is one wine, point shape shows whether it is red or white, and fill color shows its sensory quality score. Data are from the wine_quality dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-437)Red and white wines separated by their chemistry, using a non-linear method. A scatter plot of a UMAP (uniform manifold approximation and projection) embedding, with the first UMAP dimension (Dim_1) on the x-axis and the second (Dim_2) on the y-axis; the axes have no units and no direct chemical meaning. Each point is one wine, point shape shows whether it is red or white, and fill color shows its sensory quality score. Data are from the wine_quality dataset used in UMD CHEM5725.</p>
</div>

In the UMAP plot, each point’s coordinates (Dim_1 and Dim_2) are derived from UMAP’s algorithm, which strives to preserve the overall topology of the data. As a result, UMAP might reveal clusters or continuous gradients related to wine quality and type that aren’t as apparent with PCA.

t‑SNE (t‑Distributed Stochastic Neighbor Embedding) is another popular non-linear dimensionality reduction technique. It excels at revealing clusters but can sometimes distort the global structure in favor of preserving local relationships. Although we’re not showing a full t‑SNE example here, t‑SNE can be run using the runMatrixAnalysis() function by specifying analysis = "tsne" (see below). Note that tsne fails with samples that have duplicate analyte values, so we have to filter out any duplicates.


``` r
wine_quality_deduplicated <- wine_quality[!duplicated(wine_quality[4:14]),]
tsne_results <- runMatrixAnalysis(
  data = wine_quality_deduplicated,
  analysis = "tsne",
  columns_w_values_for_single_analyte = colnames(wine_quality)[4:14],
  columns_w_sample_ID_info = c("ID", "type", "quality_score", "quality_category")
)
```

From there, the t‑SNE dimensions can be plotted in a similar fashion to the PCA and UMAP examples.

Both UMAP and t‑SNE provide powerful alternatives to PCA when the data’s structure is non-linear. They can help uncover hidden patterns and clusters by focusing on preserving local relationships (UMAP while maintaining a sense of global structure, and t‑SNE by emphasizing the neighborhood structure of the data).

#### concept check {-}

UMAP cannot run in the browser, but t-SNE can. Fill in the blank with the analysis that runs t-SNE on the Alaska lakes, then press Run two or three times and watch the plot.

<div class="webr-cell"><textarea class="webr-code">AK_lakes_tsne <- runMatrixAnalysis(
  data = alaska_lake_data_wide,
  analysis = "____",
  columns_w_values_for_single_analyte = colnames(alaska_lake_data_wide)[3:15],
  columns_w_sample_ID_info = c("lake", "park")
)

ggplot(AK_lakes_tsne, aes(x = Dim_1, y = Dim_2, fill = park)) +
  geom_point(shape = 21, size = 4) +
  theme_classic()</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="t-SNE starts from a random arrangement, so each run can rotate, flip or rearrange the picture, and its axes are not combinations of the analytes the way principal components are. What is worth reading is which lakes end up near each other. To ask which analytes drive a separation, go back to the PCA ordination.">
<p class="scq">Self-check: the picture changes a little each time the cell runs. What can you safely read from a t-SNE plot?</p>
<label><input type="radio"> How much of the variance Dim_1 explains</label>
<label><input type="radio"> Which lakes sit close to each other, but not what the axes mean</label>
<label><input type="radio"> Which analyte drives Dim_1, from the direction of the separation</label>
</div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/9_dimensional_reduction.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/9_dimensional_reduction_flowchart.png" alt="Choosing a dimensionality reduction. This decision flowchart starts from a data set with too many variables to plot directly and ends at a value for the analysis argument of runMatrixAnalysis. Yellow boxes are questions about the data or the goal and green boxes are recommended analyses." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-439)Choosing a dimensionality reduction. This decision flowchart starts from a data set with too many variables to plot directly and ends at a value for the analysis argument of runMatrixAnalysis. Yellow boxes are questions about the data or the goal and green boxes are recommended analyses.</p>
</div>

Dimensionality reduction places samples with many measurements on a two-dimensional plot, where nearby samples have similar profiles. **PCA is the one to use when the axes need explaining**: each principal component is a combination of the analytes, the ordination shows which analytes drive each one (ranked by the size of the loading, ignoring its sign), and the scree plot shows how much of the variance each principal component describes. PCA scales every analyte first, and the ordination plot needs `coord_fixed()` so that distances in the two directions can be compared. **UMAP and t-SNE are non-linear** and can reveal clusters or curved gradients that PCA misses, but their axes have no quantitative meaning and each run can come out a little differently, so these should only be used to interpret local structures, not data set-wide layout.

:::

| `analysis` or function | What it returns or does | What to set or watch |
|---|---|---|
| `"pca"` | scores: one row per sample, with `Dim_1`, `Dim_2` | `columns_w_values_for_single_analyte`, `columns_w_sample_ID_info`, then `coord_fixed()` on the plot |
| `"pca_ord"` | loadings: one row per analyte | rank with `arrange(desc(abs(Dim_1)))`, draw with `geom_segment()` and `geom_circle()` |
| `"pca_dim"` | `percent_variance_explained` for each `principal_component` | scree plot, or `filter(principal_component == 1)` for one value |
| biplot | scores and loadings on shared axes | `geom_point()` from `"pca"` plus `geom_segment()` from `"pca_ord"` |
| `pcaVisualizer()` | linked scores, ordination and heat map panels | `data` plus the two column arguments, desktop R only |
| `"umap"` | non-linear embedding | axes have no meaning, runs vary, does not run in browser cells |
| `"tsne"` | non-linear embedding that favors local clusters | remove samples with duplicate analyte values first, runs vary |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/dimensionality_reduction/clouds/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/dimensionality_reduction/clouds/cover.png" alt="The Shadow City cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/dimensionality_reduction/clouds/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Shadow City</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Dimensional reduction &middot; PCA scores, scree + loadings</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">A storm has caught your glider and will not let go, carrying you around a city that is seven dimensions deep and reaches you only as shadows. Sample the cloud-gardens drifting through the storm to chart it, find the two headings where the city falls into line, and follow them out.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/dimensionality_reduction/henges/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/dimensionality_reduction/henges/cover.png" alt="The Portal Henges cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/dimensionality_reduction/henges/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Portal Henges</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Dimensional reduction &middot; PCA scores, scree + loadings</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">You wake on a starlit beach inside a ring of standing arches, sick from a teleport gone wrong. Gather the ingredients for an old cure that can only be brewed under the stars, then travel the arches home.</div>
</div>
</div>
</div>

<!-- legacy exercises (pre-escape-rooms), kept per convention:
- Based on the chemical measurements in the beer components dataset, which is more similar to hops, hop oil or hop extract? Note that, for simplicity, you may wish to ignore the columns "analyte_odor" and "analyte_class" in your analysis.

- What are the top two markers for red versus white wine in the wine_quality dataset? Note that you may need to assign each bottle a unique ID as follows: `wine_quality <- select(mutate(wine_quality, ID = seq(1,6497,1)), ID, everything())`.
-->

<hr>

## further reading {-}

- [StatQuest: Principal Component Analysis (PCA), Step-by-Step](https://www.youtube.com/watch?v=FgakZw6K1QQ&list=PLblh5JKOoLUIcdlgu78MnlATeyx4cEVeR). A visually intuitive YouTube explanation of PCA that breaks down the algorithm step by step using clear graphics, part of a curated playlist on statistical analysis.

- [Understanding UMAP](https://pair-code.github.io/understanding-umap/). A Pair Code blog post covering both the intuition and practical applications of UMAP, bridging the gap between the algorithm's theoretical foundations and real-world use cases.

- [UMAP: Mathematical Details](https://www.youtube.com/watch?v=jth4kEvJ3P8). A YouTube video that walks through the mathematical underpinnings of UMAP in an accessible way, for viewers who want to understand how the algorithm works behind the scenes.

________________________________________________________________________________________________
________________________________________________________________________________________________
________________________________________________________________________________________________

# (PART) LINEAR MODELS


# comparing groups {#comparing-means -}

::: {.chapter-card}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/hawaii_aquifers.jpeg" alt="" width="100%" style="display: block; margin: auto;" />

<div class="cc-title-slot"></div>

**Are these two things the same?** Does one aquifer hold more potassium than another, did a treatment change the amount of a metabolite, or do plants from two sites differ in leaf chemistry? Some difference between two groups is expected by chance alone, so a statistical test asks how likely data as extreme as that in hand would be if the groups came from the same distribution. This chapter checks the distributions first, compares two groups with a t-test or a Wilcoxon test and more than two with Games-Howell or Dunn tests, and marks the results on a plot.

[One-page summary (PDF)](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/11_comparing_means.pdf){.cc-btn target="_blank"} [Jump to the chapter summary](#comparing-means-summary){.cc-btn .ghost}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/11_comparing_means_flowchart.png" alt="Choosing a test for comparing groups. This decision flowchart starts from the number of groups being compared and ends at the function to run. Yellow boxes are questions about the data and green boxes are recommended tests." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-464)Choosing a test for comparing groups. This decision flowchart starts from the number of groups being compared and ends at the function to run. Yellow boxes are questions about the data and green boxes are recommended tests.</p>
</div>

:::

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","ggplot2","readr"], datasets: [{ name: "hawaii_aquifers", url: "/phylochemistry/sample_data/hawaii_aquifers.csv" }], setup: "suppressMessages({library(dplyr); library(ggplot2); library(readr)}); K_data <- dplyr::filter(hawaii_aquifers, analyte == 'K')" };
</script>

Many of the concepts discussed in this chapter are easier to think about with an example in mind. For that, suppose we are analytical chemists on Hawaii, studying the chemistry of the island's aquifers with the data set `hawaii_aquifers` in hand. The output below shows the structure of the data set: we have 990 measurements of 9 different analytes in multiple wells, each of which draws on one of 10 aquifers.


``` r
hawaii_aquifers
## # A tibble: 954 × 6
##    aquifer_code well_name         longitude latitude analyte
##    <chr>        <chr>                 <dbl>    <dbl> <chr>  
##  1 aquifer_1    Alewa_Heights_Sp…        NA       NA SiO2   
##  2 aquifer_1    Alewa_Heights_Sp…        NA       NA Cl     
##  3 aquifer_1    Alewa_Heights_Sp…        NA       NA Mg     
##  4 aquifer_1    Alewa_Heights_Sp…        NA       NA Na     
##  5 aquifer_1    Alewa_Heights_Sp…        NA       NA K      
##  6 aquifer_1    Alewa_Heights_Sp…        NA       NA SO4    
##  7 aquifer_1    Alewa_Heights_Sp…        NA       NA HCO3   
##  8 aquifer_1    Alewa_Heights_Sp…        NA       NA dissol…
##  9 aquifer_1    Alewa_Heights_Sp…        NA       NA Ca     
## 10 aquifer_1    Beretania_High_S…        NA       NA SiO2   
## # ℹ 944 more rows
## # ℹ 1 more variable: abundance <dbl>
unique(hawaii_aquifers$aquifer_code)
##  [1] "aquifer_1"  "aquifer_2"  "aquifer_3"  "aquifer_4" 
##  [5] "aquifer_5"  "aquifer_6"  "aquifer_7"  "aquifer_8" 
##  [9] "aquifer_9"  "aquifer_10"
```
Importantly, there are many wells that draw on each aquifer, as shown in the graph below.


``` r
hawaii_aquifers %>%
  select(aquifer_code, well_name) %>%
  group_by(aquifer_code) %>%
  summarize(n_wells = length(unique(well_name))) -> aquifers_summarized

aquifers_summarized
## # A tibble: 10 × 2
##    aquifer_code n_wells
##    <chr>          <int>
##  1 aquifer_1         12
##  2 aquifer_10         7
##  3 aquifer_2          5
##  4 aquifer_3          3
##  5 aquifer_4         16
##  6 aquifer_5          4
##  7 aquifer_6         12
##  8 aquifer_7          9
##  9 aquifer_8          3
## 10 aquifer_9         30

ggplot(aquifers_summarized) + geom_col(aes(x = n_wells, y = aquifer_code))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-466-1.png" alt="Number of wells drawing on each Hawaiian aquifer. Horizontal bar chart of the number of distinct wells sampled (x axis) for each of the ten aquifers (y axis); each bar is one aquifer. Every aquifer is represented by more than one well, so the wells can be treated as repeated, independent measurements of their aquifer. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-466)Number of wells drawing on each Hawaiian aquifer. Horizontal bar chart of the number of distinct wells sampled (x axis) for each of the ten aquifers (y axis); each bar is one aquifer. Every aquifer is represented by more than one well, so the wells can be treated as repeated, independent measurements of their aquifer. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725.</p>
</div>

<!-- To run these statistical analyses, we will need several new R packages: `rstatix`, `agricolae`, and `multcompView`. Please install these with `install.packages("rstatix")`, `install.packages("agricolae")`, and `install.packages("multcompView")`. Load them into your R session using `library(rstatix)`, `library(agricolae)`, and `library(multcompView)`.
 -->
<!-- ```{r, echo = FALSE, message = FALSE}
library(phylochemistry)
library(rstatix)
library(agricolae)
library(multcompView)
``` -->

## definitions {-}

1. **populations and independent measurements**: When we are comparing means, we are comparing two *sets* of values. It is important to consider where these values came from in the first place. In particular, it is usually useful to think of these values as representatives of larger populations. In the example of our aquifer data set, we can think of the measurements from different wells drawing on the same aquifer as independent measurements of the "population" (i.e. the aquifer).

2. **the null hypothesis**: When we conduct a statistical test, we are testing the null hypothesis. The null (think "default") hypothesis is that there is no difference between the distributions (which is where the name "null" comes from). In the example of our aquifers, let's say that we're interested in whether two aquifers have different abundances of potassium - in this case the null hypothesis is that they do not differ, in other words, that they have the same amount of potassium.

3. **the *p* value**: The *p* value represents the probability of getting data as extreme as our results if the null hypothesis is true. In other words: the *p* value is the probability that we would observe the differences in our samples that we did, if in fact there were no differences in the populations at all. To continue with our example: suppose we measure potassium levels in 10% of the wells that access each aquifer and find that aquifer_1 has potassium levels of 14 +/- 2 and aquifer_2 has potassium levels of 12 +/- 1. Suppose that we then conduct a statistical test and get a p value of 0.04. This means that, assuming the aquifers have the same potassium levels (i.e. assuming the null hypothesis is true), there is a 4% chance of getting values at least as extreme as the ones we measured. In other words, IF the aquifers have the same potassium abundance, it is pretty unlikely that we would have obtained the measurements that we did.

Please note that the *p* value is not the probability of a detected difference being a false positive. The probability of a false positive requires additional information in order to be calculated. For further discussion please see the end of this chapter.

#### concept check {-}

<div class="selfcheck" data-answer="1" data-explain="The p value is calculated by assuming the null hypothesis is true: if the two aquifers really had the same distribution of potassium, data at least this extreme would turn up about 4% of the time. It says nothing directly about how likely the difference is to be real, or to be a false positive; working that out needs information the test does not have.">
<p class="scq">Self-check: A test comparing potassium in two aquifers gives p = 0.04. Which statement is correct?</p>
<label><input type="radio"> There is a 4% chance that the difference you found is a false positive</label>
<label><input type="radio"> If the two aquifers had the same distribution of potassium, data at least this extreme would turn up about 4% of the time</label>
<label><input type="radio"> There is a 96% chance that the two aquifers really differ in potassium</label>
</div>

<hr>

## distributions {-}

Before comparing two means, first look at the two distributions. This initial inspection is not a formality. Every statistical test in this chapter makes assumptions about the *shape* of the data (the parametric tests assume each group is roughly normally distributed, and the rank tests assume the groups have similar shapes), and a mean on its own reveals nothing about either. Two groups can have identical means and completely different distributions, and a bar chart of the means will hide that perfectly (#barbarcharts). So, it is worth knowing how to draw a distribution in full rather than relying solely on summary statistics.

By using multiple geoms, a single plot can show the summary (mean, median, etc.), the density, and the raw observations at once. In the plot below, the half-eye gives the density, the boxplot the quartiles, and the dots every actual measurement, showing the shape, the spread and the sample size in one picture:


``` r
mpg %>% filter(cyl %in% c(4,6,8)) %>%
  ggplot(aes(x = factor(cyl), y = hwy, fill = factor(cyl))) +
  ggdist::stat_halfeye(
    adjust = 0.5, justification = -0.2, .width = 0, point_colour = NA
  ) +
  geom_boxplot(width = 0.12, outlier.color = NA, alpha = 0.5) +
  ggdist::stat_dots(side = "left", justification = 1.1, binwidth = .25)
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-467-1.png" alt="Highway fuel economy of cars with four, six and eight cylinders, drawn three ways at once. For each cylinder count (x axis, also encoded by fill color), the half-eye on the right shows the density of highway fuel economy (miles per gallon, y axis), the boxplot shows the median and quartiles, and the dots on the left show every individual car, one dot per car. Data are the 'mpg' dataset from the ggplot2 package (US EPA fuel economy data for 1999 and 2008 models)." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-467)Highway fuel economy of cars with four, six and eight cylinders, drawn three ways at once. For each cylinder count (x axis, also encoded by fill color), the half-eye on the right shows the density of highway fuel economy (miles per gallon, y axis), the boxplot shows the median and quartiles, and the dots on the left show every individual car, one dot per car. Data are the 'mpg' dataset from the ggplot2 package (US EPA fuel economy data for 1999 and 2008 models).</p>
</div>

Look at what this shows that a bar chart would not: how many observations there actually are, whether the distribution is skewed, and whether any group is bimodal. All three change which statistical test would be needed to complete the work described in the next section.

#### concept check {-}

`K_data` (the potassium rows of `hawaii_aquifers`) is already loaded. Fill in the blank with the geom function that draws one point at the exact value of every individual measurement, on top of the boxplots, then press Run.

<div class="webr-cell"><textarea class="webr-code">ggplot(K_data, aes(x = abundance, y = aquifer_code)) +
  geom_boxplot() +
  ____(color = "maroon", alpha = 0.6, size = 2) +
  theme_classic()</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Aquifer 9 has 33 potassium measurements, far more than any other aquifer, while aquifers 3 and 8 have only three each. A boxplot drawn from three points looks just as solid as one drawn from thirty-three, which is exactly what the raw points reveal and a summary hides.">
<p class="scq">Self-check: With the points drawn, which aquifer has the most potassium measurements behind its boxplot?</p>
<label><input type="radio"> aquifer_3</label>
<label><input type="radio"> aquifer_7</label>
<label><input type="radio"> aquifer_9</label>
</div>

<hr>

## test selection {-}

When we are comparing means, we need to first determine what kind of statistical tests we can use with our data. If our data can be reasonably modeled by a normal distribution, then we can use what are called "parametric" tests. Under those conditions they are the most powerful choice, meaning they can detect smaller differences as statistically significant. If the data are not normally distributed within each group we are comparing, the p-values from parametric tests may no longer be accurate, especially with small samples, so we switch to "non-parametric" tests, whose p-values hold up regardless of the shape of the data. Non-parametric tests are not simply weaker versions of the parametric ones: with skewed data or a few outliers, they are often the more powerful choice as well.

A helpful way to think about the non-parametric tests in this chapter is that each one ranks all of the values, then does something close to its parametric partner on those ranks. The Wilcox test behaves much like a t-test run on ranks, and the Dunn test (for more than two groups) much like a set of pairwise comparisons run on ranks. This is an approximation rather than exactly what the software computes, but it explains why these tests do not need normally distributed data: ranks always run from 1 to N, whatever the measurements looked like, so a skewed distribution or an extreme value cannot distort them.

So, the first question we must answer is whether each group within our data can be sufficiently approximated using a normal distribution. We can check our data for normality using the Shapiro test. Let's use the `hawaii_aquifers` data as an example, and let's consider only the element potassium:


``` r
K_data <- hawaii_aquifers %>%
  filter(analyte == "K")
  K_data
## # A tibble: 106 × 6
##    aquifer_code well_name         longitude latitude analyte
##    <chr>        <chr>                 <dbl>    <dbl> <chr>  
##  1 aquifer_1    Alewa_Heights_Sp…       NA      NA   K      
##  2 aquifer_1    Beretania_High_S…       NA      NA   K      
##  3 aquifer_1    Beretania_Low_Se…       NA      NA   K      
##  4 aquifer_1    Kuliouou_Well         -158.     21.3 K      
##  5 aquifer_1    Manoa_Well_II         -158.     21.3 K      
##  6 aquifer_1    Moanalua_Wells_P…     -158.     21.4 K      
##  7 aquifer_1    Moanalua_Wells_P…     -158.     21.4 K      
##  8 aquifer_1    Moanalua_Wells_P…     -158.     21.4 K      
##  9 aquifer_1    Nuuanu_Aerator_W…     -158.     21.4 K      
## 10 aquifer_1    Palolo_Tunnel         -158.     21.3 K      
## # ℹ 96 more rows
## # ℹ 1 more variable: abundance <dbl>
```

To work with two means, let's just look at aquifers 1 and 6:


``` r
K_data_1_6 <- K_data %>%
    filter(aquifer_code %in% c("aquifer_1", "aquifer_6"))

K_data_1_6
## # A tibble: 24 × 6
##    aquifer_code well_name         longitude latitude analyte
##    <chr>        <chr>                 <dbl>    <dbl> <chr>  
##  1 aquifer_1    Alewa_Heights_Sp…       NA      NA   K      
##  2 aquifer_1    Beretania_High_S…       NA      NA   K      
##  3 aquifer_1    Beretania_Low_Se…       NA      NA   K      
##  4 aquifer_1    Kuliouou_Well         -158.     21.3 K      
##  5 aquifer_1    Manoa_Well_II         -158.     21.3 K      
##  6 aquifer_1    Moanalua_Wells_P…     -158.     21.4 K      
##  7 aquifer_1    Moanalua_Wells_P…     -158.     21.4 K      
##  8 aquifer_1    Moanalua_Wells_P…     -158.     21.4 K      
##  9 aquifer_1    Nuuanu_Aerator_W…     -158.     21.4 K      
## 10 aquifer_1    Palolo_Tunnel         -158.     21.3 K      
## # ℹ 14 more rows
## # ℹ 1 more variable: abundance <dbl>

ggplot(K_data_1_6, aes(x = aquifer_code, y = abundance)) +
    geom_boxplot() +
    geom_point()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-469-1.png" alt="Potassium in aquifers 1 and 6. Boxplots of potassium abundance (y axis) for the two aquifers (x axis), with each point one measurement from a well drawing on that aquifer; there are twelve measurements in each aquifer. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-469)Potassium in aquifers 1 and 6. Boxplots of potassium abundance (y axis) for the two aquifers (x axis), with each point one measurement from a well drawing on that aquifer; there are twelve measurements in each aquifer. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725.</p>
</div>

Are these data normally distributed? Let's get a first approximation by looking at a plot:


``` r
K_data_1_6 %>%
  ggplot(aes(x = abundance)) +
    geom_histogram(bins = 30) +
    facet_wrap(~aquifer_code) +
    geom_density(aes(y = ..density..*10), color = "blue")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-470-1.png" alt="Distributions of potassium in aquifers 1 and 6. Histograms (gray bars, 30 bins) of potassium abundance (x axis), one panel per aquifer, in which the height of each bar is the number of measurements in that bin. A density curve (blue line) is drawn over each histogram, multiplied by ten so that it shares the y axis with the bars, which is why that axis is labeled density * 10. With twelve measurements per aquifer, it is hard to judge by eye whether either distribution is normal. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-470)Distributions of potassium in aquifers 1 and 6. Histograms (gray bars, 30 bins) of potassium abundance (x axis), one panel per aquifer, in which the height of each bar is the number of measurements in that bin. A density curve (blue line) is drawn over each histogram, multiplied by ten so that it shares the y axis with the bars, which is why that axis is labeled density * 10. With twelve measurements per aquifer, it is hard to judge by eye whether either distribution is normal. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725.</p>
</div>

Based on this graphic, it's hard to say! Let's use a statistical test to help. When we want to run the Shapiro test, we are looking to see if each group has normally distributed here (here group is "aquifer_code", i.e. aquifer_1 and aquifer_6). This means we need to `group_by(aquifer_code)` before we run the test:


``` r
K_data_1_6 %>%
  group_by(aquifer_code) %>% 
  shapiroTest(abundance)
## # A tibble: 2 × 4
##   aquifer_code variable statistic     p
##   <chr>        <chr>        <dbl> <dbl>
## 1 aquifer_1    values       0.885 0.102
## 2 aquifer_6    values       0.914 0.239
```

Both p-values are above 0.05! This means that the distributions are not significantly different from a normal distribution. What about the spread of the two groups? The t-test used in this course is Welch's t-test, which does not assume the two groups have equal variances, so for two groups there is no need to test the variances before choosing a test. (Student's t-test, the older version, does assume equal variances. It is barely more powerful when that assumption holds and can give badly misleading p-values when it does not, which is why Welch's version is the default.)

#### concept check {-}

This time compare aquifer 1 with aquifer 9. Fill in the blank with the column that makes the Shapiro test look within each aquifer separately, then press Run.

<div class="webr-cell"><textarea class="webr-code">K_data_1_9 <- K_data %>%
  filter(aquifer_code %in% c("aquifer_1", "aquifer_9"))

K_data_1_9 %>%
  group_by(____) %>%
  shapiroTest(abundance)</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Aquifer 1 passes (p = 0.10), but aquifer 9 does not (p = 0.00002): its potassium values are significantly different from a normal distribution. The t-test's p value may then be inaccurate, so the comparison calls for the rank-based Wilcox test.">
<p class="scq">Self-check: Based on the Shapiro results, which test should compare potassium in aquifers 1 and 9?</p>
<label><input type="radio"> The Wilcox test, because aquifer 9 is significantly different from a normal distribution</label>
<label><input type="radio"> The t-test, because aquifer 1 is not significantly different from a normal distribution</label>
<label><input type="radio"> The t-test, because aquifer 9 has more than thirty measurements</label>
</div>

<hr>

## two means {-}

Now, since our data passed the Shapiro test, we can use a t-test. A t-test is a parametric test. This means that it relies on modeling the data using a normal distribution in order to make comparisons. When its assumptions hold, it is also the most powerful test available, meaning it is the most likely to detect a difference in means, assuming one is present. Like every test in this chapter, it takes a formula written with a tilde (`~`). The **response**, the measured value being compared, goes on the left of the tilde, and the **predictor**, here the column that sorts the measurements into groups, goes on the right. In `abundance ~ aquifer_code`, the response is `abundance` and the predictor is `aquifer_code`. The regression and ANOVA chapters use the same `response ~ predictor` form, where a predictor can also be a number. Let's try it out:


``` r
K_data_1_6 %>%
  tTest(abundance ~ aquifer_code)
## # A tibble: 1 × 8
##   .y.       group1 group2    n1    n2 statistic    df      p
## * <chr>     <chr>  <chr>  <int> <int>     <dbl> <dbl>  <dbl>
## 1 abundance aquif… aquif…    12    12     -2.75  20.5 0.0121
```

A p-value of 0.012! This is below 0.05, meaning that if the two aquifers truly had the same mean, we would only observe a difference at least this extreme about 1.2% of the time. That gives us fairly strong evidence that the means differ. Suppose that our data had not passed the Shapiro test. We would then need to use a Wilcox test. The Wilcox test is a non-parametric test, which means that it does not use a normal distribution to model the data in order to make comparisons. Instead, it compares the groups using the ranks of the measurements rather than the measurements themselves, so its p-value does not depend on the shape of the distribution. For fun, let's try that one out and compare the p-values from the two methods:


``` r
K_data_1_6 %>%
  wilcoxTest(abundance ~ aquifer_code)
## # A tibble: 1 × 7
##   .y.       group1    group2       n1    n2 statistic      p
## * <chr>     <chr>     <chr>     <int> <int>     <dbl>  <dbl>
## 1 abundance aquifer_1 aquifer_6    12    12      33.5 0.0252
```

A p-value of 0.028! This is higher than the t-test's value (0.012) because the Wilcox test works with less information. Rather than the measured values themselves, it pools both groups, ranks every observation from smallest to largest, and asks whether values from one group tend to rank higher than those from the other. Its null hypothesis is that both groups come from the same distribution. If the two aquifers really had identical distributions, we would see a result this extreme only about 2.8% of the time.

Strictly speaking, then, the Wilcox test compares neither means nor medians. When the two distributions share a shape and are simply shifted relative to one another, its question reduces to whether the medians differ, which is why the median is the usual summary to report alongside a Wilcox result. When the shapes clearly do not match, still report the medians as a description, but phrase the conclusion as "values in group A tend to be higher than values in group B."

Working on ranks also makes the test resistant to outliers. A reading ten times larger than the rest still counts only as the top rank, whereas the same reading can drag a mean a long way. Ranking also means the two tests can disagree, and occasionally point in opposite directions. Consider nitrate measured in 30 soil samples from each of two orchards. Every north sample sits between 13 and 17 mg/kg. Most south samples are lower, between 8 and 12, but eight of them come from beds near a manure store and read between 80 and 120:


``` r
orchards <- tibble(
  orchard = rep(c("north", "south"), each = 30),
  nitrate = c(seq(13, 17, length.out = 30),
              seq(8, 12, length.out = 22), seq(80, 120, length.out = 8))
)

ggplot(orchards, aes(x = orchard, y = nitrate)) +
  geom_jitter(width = 0.1, height = 0)
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-474-1.png" alt="Nitrate in soil samples from two orchards. Strip plot of nitrate concentration (mg/kg, y axis) for the north and south orchards (x axis); each point is one soil sample. Most south samples sit below every north sample, but eight very high south readings pull the south mean above the north mean. Data are a constructed teaching example." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-474)Nitrate in soil samples from two orchards. Strip plot of nitrate concentration (mg/kg, y axis) for the north and south orchards (x axis); each point is one soil sample. Most south samples sit below every north sample, but eight very high south readings pull the south mean above the north mean. Data are a constructed teaching example.</p>
</div>

``` r

orchards %>%
  group_by(orchard) %>%
  summarize(mean = mean(nitrate), median = median(nitrate))
## # A tibble: 2 × 3
##   orchard  mean median
##   <chr>   <dbl>  <dbl>
## 1 north      15   15  
## 2 south      34   10.8
```

The south orchard has the higher mean (34 vs 15) but the lower median (10.8 vs 15). Now both tests:


``` r
orchards %>%
  tTest(nitrate ~ orchard)
## # A tibble: 1 × 8
##   .y.     group1 group2    n1    n2 statistic    df     p
## * <chr>   <chr>  <chr>  <int> <int>     <dbl> <dbl> <dbl>
## 1 nitrate north  south     30    30     -2.53  29.1 0.017

orchards %>%
  wilcoxTest(nitrate ~ orchard)
## # A tibble: 1 × 7
##   .y.     group1 group2    n1    n2 statistic       p
## * <chr>   <chr>  <chr>  <int> <int>     <dbl>   <dbl>
## 1 nitrate north  south     30    30       660 0.00161
```

Both p-values are below 0.05, and the two results point in opposite directions. The t-test says the south orchard has significantly more nitrate on average, because eight very high readings raise its mean. The Wilcox test says north samples tend to be higher, because 22 of the 30 south samples sit below every north sample. Neither test is wrong. They are answering different questions, and a plain plot of each data points shows which question matters for the data at hand: here, whether the concern is the total nitrate load (the mean) or the condition of a typical bed (the ranks).

#### concept check {-}

`K_data_1_9` from the last check is still in the session. Fill in the blank with the test the Shapiro results called for, then press Run.

<div class="webr-cell"><textarea class="webr-code">K_data_1_9 %>%
  ____(abundance ~ aquifer_code)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="The Wilcox test gives p = 0.35. If potassium in the two aquifers came from the same distribution, data at least this extreme would turn up about a third of the time, so there is no good evidence that values in one aquifer tend to be higher than in the other. That is not the same as showing the aquifers are identical: a test can fail to find a difference that is really there.">
<p class="scq">Self-check: What does the result tell you about aquifers 1 and 9?</p>
<label><input type="radio"> The two aquifers have been shown to have the same potassium distribution</label>
<label><input type="radio"> There is no good evidence that potassium values in one aquifer tend to be higher than in the other</label>
<label><input type="radio"> There is a 35% chance that the two aquifers differ in potassium</label>
</div>

<hr>

## more than two means {-}

In the previous section we compared two means. What if we want to compare means from more than two study subjects? The first step is again to determine which tests to use. Let's consider our hawaii aquifer data again, though this time let's use all the aquifers, not just two:


``` r
K_data <- hawaii_aquifers %>%
  filter(analyte == "K")

K_data
## # A tibble: 106 × 6
##    aquifer_code well_name         longitude latitude analyte
##    <chr>        <chr>                 <dbl>    <dbl> <chr>  
##  1 aquifer_1    Alewa_Heights_Sp…       NA      NA   K      
##  2 aquifer_1    Beretania_High_S…       NA      NA   K      
##  3 aquifer_1    Beretania_Low_Se…       NA      NA   K      
##  4 aquifer_1    Kuliouou_Well         -158.     21.3 K      
##  5 aquifer_1    Manoa_Well_II         -158.     21.3 K      
##  6 aquifer_1    Moanalua_Wells_P…     -158.     21.4 K      
##  7 aquifer_1    Moanalua_Wells_P…     -158.     21.4 K      
##  8 aquifer_1    Moanalua_Wells_P…     -158.     21.4 K      
##  9 aquifer_1    Nuuanu_Aerator_W…     -158.     21.4 K      
## 10 aquifer_1    Palolo_Tunnel         -158.     21.3 K      
## # ℹ 96 more rows
## # ℹ 1 more variable: abundance <dbl>

ggplot(data = K_data, aes(y = aquifer_code, x = abundance)) +
  geom_boxplot() +
  geom_point(color = "maroon", alpha = 0.6, size = 3)
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-476-1.png" alt="Potassium in all ten Hawaiian aquifers. Boxplots of potassium abundance (x axis) for each aquifer (y axis), with each maroon point one measurement from a well drawing on that aquifer. The number of measurements ranges from three (aquifers 3 and 8) to thirty-three (aquifer 9). Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-476)Potassium in all ten Hawaiian aquifers. Boxplots of potassium abundance (x axis) for each aquifer (y axis), with each maroon point one measurement from a well drawing on that aquifer. The number of measurements ranges from three (aquifers 3 and 8) to thirty-three (aquifer 9). Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725.</p>
</div>

Let's check visually to see if each group is normally distributed:


``` r
K_data %>%
  group_by(aquifer_code) %>%
  ggplot(aes(x = abundance)) +
    geom_histogram(bins = 30) +
    facet_wrap(~aquifer_code) +
    geom_density(aes(y = ..density..*10), colour = "blue")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-477-1.png" alt="Distributions of potassium in each of the ten Hawaiian aquifers. Histograms (gray bars, 30 bins) of potassium abundance (x axis), one panel per aquifer, in which the height of each bar is the number of measurements in that bin. A density curve (blue line) is drawn over each histogram, multiplied by ten so that it shares the y axis with the bars, which is why that axis is labeled density * 10. Aquifers with only a few measurements give histograms too sparse to judge normality by eye. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-477)Distributions of potassium in each of the ten Hawaiian aquifers. Histograms (gray bars, 30 bins) of potassium abundance (x axis), one panel per aquifer, in which the height of each bar is the number of measurements in that bin. A density curve (blue line) is drawn over each histogram, multiplied by ten so that it shares the y axis with the bars, which is why that axis is labeled density * 10. Aquifers with only a few measurements give histograms too sparse to judge normality by eye. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725.</p>
</div>

Again, it is somewhat hard to tell visually if these data are normally distributed, so let's check with the Shapiro test. Don't forget: with the Shapiro test, we are looking within each group and so need to `group_by()`:


``` r
K_data %>%
  group_by(aquifer_code) %>%
  shapiroTest(abundance)
## # A tibble: 10 × 4
##    aquifer_code variable statistic         p
##    <chr>        <chr>        <dbl>     <dbl>
##  1 aquifer_1    values       0.885 0.102    
##  2 aquifer_10   values       0.864 0.163    
##  3 aquifer_2    values       0.913 0.459    
##  4 aquifer_3    values       0.893 0.363    
##  5 aquifer_4    values       0.948 0.421    
##  6 aquifer_5    values       0.993 0.972    
##  7 aquifer_6    values       0.914 0.239    
##  8 aquifer_7    values       0.915 0.355    
##  9 aquifer_8    values       0.842 0.220    
## 10 aquifer_9    values       0.790 0.0000214
```

Based on this test, it looks like the data for aquifer 9 is significantly different from a normal distribution (Shapiro test p < 0.05), while the other nine aquifers are not.

With more than two groups, running a separate t-test on every pair would multiply the chances of a false positive. Ten aquifers make 45 pairs, and at a 0.05 threshold about two of those 45 would come out significant by chance alone even if no aquifer differed from any other. The tests below compare every pair at once and correct the p-values for the number of comparisons made. (An ANOVA is often run first, to ask whether any group differs at all. It is not needed before the Games-Howell test, which makes its own correction. ANOVA answers other questions too, such as how two factors combine, and it has a chapter of its own.)

#### concept check {-}

Ten aquifers make 45 pairs. Fill in the blank so the table works that number out from the count of groups (each group pairs with every other group, and each pair is counted twice), then press Run.

<div class="webr-cell"><textarea class="webr-code">K_data %>%
  summarize(groups = n_distinct(aquifer_code)) %>%
  mutate(pairs = groups * (groups - 1) / ____)</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Ten aquifers make 45 pairs. Each separate t-test at a 0.05 threshold has a 5% chance of a false positive, so across 45 of them about two would come out significant by chance alone even if no aquifer differed from any other. The Games-Howell and Dunn tests compare every pair at once and correct the p values for the number of comparisons.">
<p class="scq">Self-check: Why compare the ten aquifers with a Games-Howell or Dunn test rather than a separate t-test on each of the 45 pairs?</p>
<label><input type="radio"> A t-test can only be run on aquifers with more than ten measurements</label>
<label><input type="radio"> The Games-Howell and Dunn tests do not need the data to be checked first</label>
<label><input type="radio"> With 45 separate tests, a few pairs would come out significant by chance alone, and the Games-Howell and Dunn tests correct for that</label>
</div>

<hr>

### Games-Howell test {-}

Let's assume for a second that every group passed the Shapiro test. This means that we could reasonably model our data with normal distributions and use a parametric test. For that we use the Games-Howell test (implemented using `gamesHowellTest`). This will essentially run a t-test on all the pairs of study subjects that we can derive from our data set (in this example, aquifer_1 vs. aquifer_2, aquifer_1 vs. aquifer_3, etc.). Like Welch's t-test, it compares each pair using those two groups' own spreads, rather than one spread shared by all the groups, so it needs no check that the groups have similar variances. After that, it will correct the p-values according to the number of comparisons that it performed. This controls the rate of type I error that we can expect from the test. These corrected values are provided to us in the `p.adj` column.


``` r
K_data %>%
  gamesHowellTest(abundance ~ aquifer_code)
## # A tibble: 45 × 8
##    .y.       group1 group2 estimate conf.low conf.high p.adj
##  * <chr>     <chr>  <chr>     <dbl>    <dbl>     <dbl> <dbl>
##  1 abundance aquif… aquif…  0.00357   -3.47      3.48  1    
##  2 abundance aquif… aquif…  1.44      -0.257     3.14  0.125
##  3 abundance aquif… aquif…  0.375     -1.36      2.11  0.997
##  4 abundance aquif… aquif… -1.15      -2.84      0.536 0.302
##  5 abundance aquif… aquif… -0.875     -2.57      0.816 0.619
##  6 abundance aquif… aquif…  1.98      -0.560     4.53  0.216
##  7 abundance aquif… aquif…  2.70       0.232     5.16  0.026
##  8 abundance aquif… aquif… -0.125     -2.04      1.79  1    
##  9 abundance aquif… aquif… -0.349     -2.12      1.42  0.999
## 10 abundance aquif… aquif…  1.44      -2.05      4.92  0.688
## # ℹ 35 more rows
## # ℹ 1 more variable: p.adj.signif <chr>
```

Using the output from our Games-Howell test, we can determine which means are similar. We can do this using the pGroups function:


``` r
groups_based_on_games_howell <- K_data %>%
  gamesHowellTest(abundance ~ aquifer_code) %>%
  pGroups()
groups_based_on_games_howell
##             treatment  group spaced_group
## aquifer_1   aquifer_1  abcde       abcde 
## aquifer_10 aquifer_10 abcdef       abcdef
## aquifer_2   aquifer_2     af       a    f
## aquifer_3   aquifer_3     bd        b d  
## aquifer_4   aquifer_4      c         c   
## aquifer_5   aquifer_5     ce         c e 
## aquifer_6   aquifer_6    abf       ab   f
## aquifer_7   aquifer_7      f            f
## aquifer_8   aquifer_8  abcde       abcde 
## aquifer_9   aquifer_9     de          de 
```

We can use the output from `pGroups` to annotate our plot:


``` r
ggplot(data = K_data, aes(y = aquifer_code, x = abundance)) +
  geom_boxplot() +
  geom_point(color = "maroon", alpha = 0.6, size = 3) +
  geom_text(data = groups_based_on_games_howell, aes(y = treatment, x = 9, label = group))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-481-1.png" alt="Potassium in the ten Hawaiian aquifers, labeled by Games-Howell test groups. Boxplots of potassium abundance (x axis) for each aquifer (y axis), with each maroon point one measurement from a well. The letters at the right come from a Games-Howell test on all 45 pairs of aquifers: aquifers that share a letter do not differ significantly (adjusted p &gt; 0.05), and aquifers with no letter in common do. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-481)Potassium in the ten Hawaiian aquifers, labeled by Games-Howell test groups. Boxplots of potassium abundance (x axis) for each aquifer (y axis), with each maroon point one measurement from a well. The letters at the right come from a Games-Howell test on all 45 pairs of aquifers: aquifers that share a letter do not differ significantly (adjusted p > 0.05), and aquifers with no letter in common do. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725.</p>
</div>

Excellent! This plot shows us, using the letters on the same line with each aquifer, which means are the same and which are different. If a letter is shared among the labels in line with two aquifers, it means that their means do not differ significantly. For example, aquifer 2 ("af") and aquifer 6 ("abf") share the letters "a" and "f", so their means do not differ significantly. Aquifer 4 ("c") and aquifer 6 share no letter, so their means do differ. Because each pair is judged on its own two spreads, aquifers whose wells agree closely, such as aquifers 4 and 5, can be told apart from others by small differences in mean, while aquifer 10, whose seven wells scatter widely, shares a letter with every other aquifer.

#### concept check {-}

Fill in the blank with the column of corrected p values, so the filter keeps only the pairs of aquifers that differ significantly, then press Run.

<div class="webr-cell"><textarea class="webr-code">K_data %>%
  gamesHowellTest(abundance ~ aquifer_code) %>%
  filter(____ < 0.05)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Sixteen rows survive the filter: 16 of the 45 pairs have an adjusted p value below 0.05. The p.adj column is the one to filter on, because it has been corrected for the number of comparisons; an uncorrected p value would let through pairs that differ only by chance.">
<p class="scq">Self-check: How many of the 45 pairs of aquifers differ significantly in potassium according to the Games-Howell test?</p>
<label><input type="radio"> 6</label>
<label><input type="radio"> 16</label>
<label><input type="radio"> 45</label>
</div>

<hr>

### Dunn test {-}

The above Games-Howell example is great, but remember - aquifer 9 did not pass the Shapiro test, so the Games-Howell test's p-values may not be accurate here, and a rank test is the more trustworthy choice. The rank-based counterpart of the Games-Howell test is the Dunn test. It pools every value from every group, ranks them all together, compares each pair's average rank within that single ranking, and then corrects the p-values for the number of comparisons. Everything said above about what the Wilcox test compares applies here too. Because the ranking is shared, the Dunn test and a pairwise Wilcox test can give slightly different answers for the same pair: with the Dunn test, a pair's ranks depend on which other groups are in the pool. (That shared ranking is the one the Kruskal test uses. The Kruskal test is the rank-based cousin of the ANOVA, and it appears in the ANOVA chapter.) Let's try:


``` r
K_data %>%
  dunnTest(abundance ~ aquifer_code)
## # A tibble: 45 × 9
##    .y.     group1 group2    n1    n2 statistic       p p.adj
##  * <chr>   <chr>  <chr>  <int> <int>     <dbl>   <dbl> <dbl>
##  1 abunda… aquif… aquif…    12     7    -0.194 0.846   1    
##  2 abunda… aquif… aquif…    12     6     2.24  0.0254  0.736
##  3 abunda… aquif… aquif…    12     3     0.866 0.387   1    
##  4 abunda… aquif… aquif…    12    17    -2.65  0.00806 0.266
##  5 abunda… aquif… aquif…    12     4    -1.12  0.263   1    
##  6 abunda… aquif… aquif…    12    12     2.51  0.0121  0.388
##  7 abunda… aquif… aquif…    12     9     3.01  0.00257 0.100
##  8 abunda… aquif… aquif…    12     3     0.143 0.886   1    
##  9 abunda… aquif… aquif…    12    33    -0.470 0.639   1    
## 10 abunda… aquif… aquif…     7     6     2.17  0.0296  0.830
## # ℹ 35 more rows
## # ℹ 1 more variable: p.adj.signif <chr>
```

This gives us adjusted p-values for all pairwise comparisons. Once again, we can use `pGroups()` to give us a compact letter display for each group, which can then be used to annotate the plot:


``` r
groups_based_on_dunn <- K_data %>%
  dunnTest(abundance ~ aquifer_code) %>%
  pGroups()
groups_based_on_dunn
##             treatment group spaced_group
## aquifer_1   aquifer_1  abcd         abcd
## aquifer_10 aquifer_10  abcd         abcd
## aquifer_2   aquifer_2   abc         abc 
## aquifer_3   aquifer_3  abcd         abcd
## aquifer_4   aquifer_4     d            d
## aquifer_5   aquifer_5   acd         a cd
## aquifer_6   aquifer_6    ab         ab  
## aquifer_7   aquifer_7     b          b  
## aquifer_8   aquifer_8  abcd         abcd
## aquifer_9   aquifer_9    cd           cd

ggplot(data = K_data, aes(y = aquifer_code, x = abundance)) +
  geom_boxplot() +
  geom_point(color = "black", alpha = 0.4, size = 2) +
  scale_x_continuous(name = "Potassium abundance", breaks = seq(0,10,1)) +
  scale_y_discrete(name = "Aquifer code") +
  geom_text(data = groups_based_on_dunn, aes(y = treatment, x = 9, label = group)) +
  theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-483-1.png" alt="Potassium in the ten Hawaiian aquifers, labeled by Dunn test groups. Boxplots of potassium abundance (x axis) for each aquifer (y axis), with each black point one measurement from a well. The letters at the right come from a Dunn test, a rank-based comparison of all 45 pairs of aquifers: aquifers that share a letter do not differ significantly (adjusted p &gt; 0.05), and aquifers with no letter in common do. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-483)Potassium in the ten Hawaiian aquifers, labeled by Dunn test groups. Boxplots of potassium abundance (x axis) for each aquifer (y axis), with each black point one measurement from a well. The letters at the right come from a Dunn test, a rank-based comparison of all 45 pairs of aquifers: aquifers that share a letter do not differ significantly (adjusted p > 0.05), and aquifers with no letter in common do. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725.</p>
</div>

Note that these groupings are different from those generated by the Games-Howell test.

#### concept check {-}

Fill in the blank with the rank-based counterpart of the Games-Howell test, then press Run.

<div class="webr-cell"><textarea class="webr-code">K_data %>%
  ____(abundance ~ aquifer_code) %>%
  filter(p.adj < 0.05)</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Aquifer 9 failed the Shapiro test. The Games-Howell test does not need the groups to have similar spreads, but it does model each group with a normal distribution, so its p values may be inaccurate here. The Dunn test works on ranks, so it does not need that assumption. Here it finds 6 significantly different pairs where the Games-Howell test found 16.">
<p class="scq">Self-check: Why is the Dunn result the one to trust for these potassium data?</p>
<label><input type="radio"> Aquifer 9 is not normally distributed, so the Games-Howell test's assumption of normal groups does not hold</label>
<label><input type="radio"> The Dunn test always finds fewer significant pairs, so it is the safer choice</label>
<label><input type="radio"> The Dunn test does not need its p values corrected for the number of comparisons</label>
</div>

<hr>

## pairs of means {-}

Oftentimes we have more than two means to compare, but rather than wanting to compare all means at once, we want to compare them in a pairwise fashion. For example, suppose we want to know if any of the aquifers contain different amounts of Na and Cl. We are not interested in testing for differences among *all* values of Na and Cl, rather, we want to test all *pairs* of Na and Cl values arising from each aquifer. That is to say, we want to compare the means in each facet of the plot below:


``` r
hawaii_aquifers %>%
  filter(analyte %in% c("Na", "Cl")) %>%
  ggplot(aes(x = analyte, y = abundance)) + geom_violin() + geom_point() + facet_grid(.~aquifer_code)
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-484-1.png" alt="Sodium and chloride in each of the ten Hawaiian aquifers. Violin plots of abundance (y axis) for chloride and sodium (x axis), one panel per aquifer; each violin shows the distribution of one analyte in one aquifer and each point is one measurement from a well. The comparison of interest is the pair of violins within each panel, not the panels against each other. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-484)Sodium and chloride in each of the ten Hawaiian aquifers. Violin plots of abundance (y axis) for chloride and sodium (x axis), one panel per aquifer; each violin shows the distribution of one analyte in one aquifer and each point is one measurement from a well. The comparison of interest is the pair of violins within each panel, not the panels against each other. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725.</p>
</div>

Fortunately, we can use an approach that is very similar to what we've learned in the earlier portions of this chapter, just with minor modifications. Let's have a look! We start with the Shapiro test, as usual (note that we group using two variables so that each analyte within each aquifer is considered as an individual distribution):


``` r
hawaii_aquifers %>%
  filter(analyte %in% c("Na", "Cl")) %>%
  group_by(analyte, aquifer_code) %>%
  shapiroTest(abundance)
## Note: Found a group with exactly 3 data points where at least two were identical.
## A tiny bit of noise was added to these data points, because the Shapiro–Wilk test
## p-value can be artificially low in such edge cases due to test mechanics.
## Consider carefully whether you want to interpret the results of the test, even with noise added.
## # A tibble: 20 × 5
##    analyte aquifer_code variable statistic        p
##    <chr>   <chr>        <chr>        <dbl>    <dbl>
##  1 Cl      aquifer_1    values       0.900 1.59e- 1
##  2 Cl      aquifer_10   values       0.486 1.09e- 5
##  3 Cl      aquifer_2    values       0.869 2.24e- 1
##  4 Cl      aquifer_3    values       0.750 9.98e- 7
##  5 Cl      aquifer_4    values       0.903 7.49e- 2
##  6 Cl      aquifer_5    values       0.849 2.24e- 1
##  7 Cl      aquifer_6    values       0.741 2.15e- 3
##  8 Cl      aquifer_7    values       0.893 2.12e- 1
##  9 Cl      aquifer_8    values       0.878 3.17e- 1
## 10 Cl      aquifer_9    values       0.420 2.68e-10
## 11 Na      aquifer_1    values       0.886 1.06e- 1
## 12 Na      aquifer_10   values       0.593 2.26e- 4
## 13 Na      aquifer_2    values       0.884 2.88e- 1
## 14 Na      aquifer_3    values       0.822 1.69e- 1
## 15 Na      aquifer_4    values       0.933 2.41e- 1
## 16 Na      aquifer_5    values       0.827 1.61e- 1
## 17 Na      aquifer_6    values       0.764 3.80e- 3
## 18 Na      aquifer_7    values       0.915 3.51e- 1
## 19 Na      aquifer_8    values       0.855 2.53e- 1
## 20 Na      aquifer_9    values       0.531 3.97e- 9
```

Looks like some of those distributions are significantly different from normal! So we need to be using non-parametric testing. If this were a simple case of two means we would use `wilcoxTest`, but we have many pairs, so we will use `pairwiseWilcoxTest` (note that with this test there are options for various styles of controlling for multiple comparisons, see: `?rstatix::pairwise_wilcox_test`):


``` r
hawaii_aquifers %>%
  filter(analyte %in% c("Na", "Cl")) %>%
  group_by(aquifer_code) %>%
  pairwiseWilcoxTest(abundance~analyte)
## # A tibble: 10 × 10
##    aquifer_code .y.      group1 group2    n1    n2 statistic
##  * <chr>        <chr>    <chr>  <chr>  <int> <int>     <dbl>
##  1 aquifer_1    abundan… Cl     Na        12    12      99.5
##  2 aquifer_10   abundan… Cl     Na         7     7      14  
##  3 aquifer_2    abundan… Cl     Na         6     6      36  
##  4 aquifer_3    abundan… Cl     Na         3     3       3  
##  5 aquifer_4    abundan… Cl     Na        17    17     189  
##  6 aquifer_5    abundan… Cl     Na         4     4      13  
##  7 aquifer_6    abundan… Cl     Na        12    12      53  
##  8 aquifer_7    abundan… Cl     Na         9     9      42  
##  9 aquifer_8    abundan… Cl     Na         3     3       6  
## 10 aquifer_9    abundan… Cl     Na        33    33     195  
## # ℹ 3 more variables: p <dbl>, p.adj <dbl>,
## #   p.adj.signif <chr>
```

Excellent! It looks like there is a statistically significant difference between the means of the abundances of Cl and Na in aquifer_2 and (surprisingly?) in aquifer_9 (perhaps due to the large number of observations?).

What would we have done if every distribution had passed the Shapiro test? Well, a `pairwiseTTest` of course! Like `tTest`, it runs Welch's t-test for each pair, so it needs no check that the two analytes have similar variances:


``` r
hawaii_aquifers %>%
  filter(analyte %in% c("Na", "Cl")) %>%
  group_by(aquifer_code) %>%
  pairwiseTTest(abundance~analyte) -> test_output
  test_output
## # A tibble: 10 × 11
##    aquifer_code .y.      group1 group2    n1    n2 statistic
##  * <chr>        <chr>    <chr>  <chr>  <int> <int>     <dbl>
##  1 aquifer_1    abundan… Cl     Na        12    12     2.11 
##  2 aquifer_10   abundan… Cl     Na         7     7     0.152
##  3 aquifer_2    abundan… Cl     Na         6     6     6.99 
##  4 aquifer_3    abundan… Cl     Na         3     3     0.439
##  5 aquifer_4    abundan… Cl     Na        17    17     1.68 
##  6 aquifer_5    abundan… Cl     Na         4     4     1.96 
##  7 aquifer_6    abundan… Cl     Na        12    12     0.583
##  8 aquifer_7    abundan… Cl     Na         9     9     0.657
##  9 aquifer_8    abundan… Cl     Na         3     3     0.881
## 10 aquifer_9    abundan… Cl     Na        33    33     0.132
## # ℹ 4 more variables: df <dbl>, p <dbl>, p.adj <dbl>,
## #   p.adj.signif <chr>
```

When the data are grouped, as they are here, `pairwiseTTest` and `pairwiseWilcoxTest` correct for multiple comparisons across all of the groups at once. Here there is one comparison per aquifer, ten in all, so the `p.adj` column holds Holm-adjusted p-values for the full set of ten comparisons, while the `p` column holds the uncorrected values. Read `p.adj` (and its stars, `p.adj.signif`) when deciding which differences are significant.

Excellent, now we see how to run parametric and non-parametric pairwise comparisons. How do we annotate plots with the output of these tests? Here is an example:


``` r

anno <- data.frame(
  xmin = test_output$group1,
  xmax = test_output$group2,
  y_position = c(150, 150, 150, 175, 80, 50, 300, 150, 50, 125),
  text = test_output$p.adj.signif,
  text_size = 10,
  text_vert_offset = 10,
  text_horiz_offset = 1.5,
  tip_length_xmin = 5,
  tip_length_xmax = 5,
  aquifer_code = test_output$aquifer_code,
  hjust = 0.5,
  vjust = 0.5
)

hawaii_aquifers %>%
  filter(analyte %in% c("Na", "Cl")) %>%
  ggplot(aes(x = analyte, y = abundance)) +
  geom_violin(fill = "gold", color = "black") +
  geom_point(shape = 21, fill = "maroon", color = "black") +
  facet_grid(.~aquifer_code) +
  geomSignif(data = anno, orientation = "horizontal") +
  scale_x_discrete(name = "Analyte") +
  scale_y_continuous(name = "Abundance") +
  theme_bw() +
  theme(
    text = element_text(size = 16)
    )
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-488-1.png" alt="Sodium and chloride in each of the ten Hawaiian aquifers, annotated with pairwise t-test results. Violin plots (gold) of abundance (y axis) for chloride and sodium (x axis), one panel per aquifer, with each maroon point one measurement from a well. The bracket in each panel joins the two analytes compared, and its label gives the significance of a pairwise t-test with Holm-adjusted p values across all ten aquifers: ns means p &gt; 0.05, and one, two, three or four stars mean p &lt; 0.05, 0.01, 0.001 or 0.0001. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-488)Sodium and chloride in each of the ten Hawaiian aquifers, annotated with pairwise t-test results. Violin plots (gold) of abundance (y axis) for chloride and sodium (x axis), one panel per aquifer, with each maroon point one measurement from a well. The bracket in each panel joins the two analytes compared, and its label gives the significance of a pairwise t-test with Holm-adjusted p values across all ten aquifers: ns means p > 0.05, and one, two, three or four stars mean p < 0.05, 0.01, 0.001 or 0.0001. Data are from the 'hawaii_aquifers' dataset used in UMD CHEM5725.</p>
</div>

#### concept check {-}

Fill in the blank with the column that splits the data into one sodium-versus-chloride comparison per aquifer, then press Run.

<div class="webr-cell"><textarea class="webr-code">hawaii_aquifers %>%
  filter(analyte %in% c("Na", "Cl")) %>%
  group_by(____) %>%
  pairwiseTTest(abundance ~ analyte) %>%
  select(aquifer_code, p, p.adj, p.adj.signif)</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Aquifer 1's uncorrected p is 0.054, but p.adj is 0.49, about nine times larger, because it has been corrected for the ten comparisons made across all the aquifers. Running ten tests gives ten chances of a false positive, and p.adj accounts for that. Aquifer 2 is the one aquifer whose p.adj is still below 0.05.">
<p class="scq">Self-check: In aquifer 1, p is 0.054 but p.adj is 0.49. Why is p.adj so much larger?</p>
<label><input type="radio"> Because aquifer 1 is not normally distributed</label>
<label><input type="radio"> Because p.adj compares sodium and chloride across every aquifer pooled together</label>
<label><input type="radio"> Because p.adj is corrected for the ten comparisons made, one per aquifer</label>
</div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

[]{#comparing-means-summary}

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/11_comparing_means.pdf){.summary-pdf target="_blank"}

Before choosing a statistical test, look at the distribution of the data in each group. **Can each group be modeled by a normal distribution?** Check with the Shapiro test within each group. If they are not significantly different from normal, use a parametric test. If they are, use a rank test, which asks whether values in one group tend to be higher than values in the other. **How many groups are being compared?** With more than two, a separate t-test on every pair multiplies the chance of a false positive, so the Games-Howell and Dunn tests compare every pair at once and correct the p-values (read `p.adj`). The t-test used in this book is Welch's, and the Games-Howell test and `pairwiseTTest` likewise judge each pair on its own two spreads, so no test in this chapter needs a check for equal variances. The *p* value is the likelihood of getting data as extreme as the data in hand if the distributions they are coming from are in fact the same. The *p* value is not the probability that a detected difference is a false positive. Choosing a test comes down to how many groups are compared and whether the data are normal. Note that ANOVA is addressed in a separate, dedicated chapter.

| Function | What it is for | How it is used in this chapter |
|---|---|---|
| `shapiroTest(abundance)` | is each group roughly normal? (p > 0.05 means not significantly different from normal) | after `group_by()` on the grouping column(s) |
| `tTest(abundance ~ aquifer_code)` | two groups, roughly normal (Welch's t-test) | `response ~ predictor` formula |
| `wilcoxTest(abundance ~ aquifer_code)` | two groups, not normal (rank test) | `response ~ predictor` formula |
| `gamesHowellTest(abundance ~ aquifer_code)` | more than two groups, every pair, roughly normal (each pair judged on its own spreads) | read `p.adj` |
| `dunnTest(abundance ~ aquifer_code)` | more than two groups, every pair, rank-based | read `p.adj` |
| `pGroups()` | letters for each group from Games-Howell or Dunn output (a shared letter means no significant difference) | piped after `gamesHowellTest` or `dunnTest`, then drawn with `geom_text()` |
| `pairwiseTTest(abundance ~ analyte)`, `pairwiseWilcoxTest(abundance ~ analyte)` | one comparison within each of several groups | after `group_by(aquifer_code)`, with `p.adj` corrected across all the groups |
| `geomSignif()` | draws brackets and stars from pairwise test output | `data =` a table built from the test output |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/comparing_means/squirrel/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/comparing_means/squirrel/cover.png" alt="Seedfall cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/comparing_means/squirrel/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Seedfall</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Comparing groups &middot; t-tests, Games-Howell + rank-based tests &middot; two players</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">A city of rooftop orchards climbs five levels up a sea cliff, and the first snow is on its way. Play as a pair: one of you starts at the harbor, the other at the lighthouse. You will test the same soil survey two different ways, and you will have to compare notes before you can light the city for winter.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/comparing_means/spa/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/comparing_means/spa/cover.png" alt="First Guest cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/comparing_means/spa/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">First Guest</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Comparing groups &middot; t-tests, Games-Howell + pairwise tests</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">You own Calmarupe, the old bathhouse spa cut into the sea cliff below Seedfall, and it is the morning after the first snow. Your rival, Diana Volpe, is already stepping into the harbor lift with her friends, your first guests of the day. Certify the water in every bath before they arrive.</div>
</div>
</div>
</div>

<hr>

## further reading {-}

- [One-Way ANOVA in R: Compare Group Means](https://www.datanovia.com/learn/biostatistics/anova/anova-in-r). When the data meet a stricter criterion, a little extra statistical power is available. If the groups' spreads are known to be similar, for example from a plot or from experience with the measurement method, the Tukey test, which pools the spread of all the groups into one estimate, detects real differences somewhat more often than the Games-Howell test. Datanovia's lesson shows the Tukey test alongside the Levene test, the usual check for equal variances, and the Games-Howell test for when the spreads differ. Keep in mind that with the three to five samples per group common in laboratory work, the Levene test rarely detects spreads that really are unequal, so passing it is weak evidence that the spreads are similar.

- [Parametric vs. Nonparametric Tests](https://statisticsbyjim.com/hypothesis-testing/nonparametric-parametric-tests/). Jim Frost breaks down when parametric tests are appropriate, the trade-offs of switching to rank-based alternatives, and how violation of assumptions affects power and interpretation.

- [The p value wars](https://link.springer.com/article/10.1007/s00259-019-04467-5). A short commentary by Ulrich Dirnagl capturing the ongoing debates about redefining statistical significance, the historical context of *p* < 0.05, and the risks of rigid thresholds versus broader inferential thinking.

- [Common statistical mistakes in biomedical research](https://elifesciences.org/articles/48175). The authors catalog frequent errors such as double dipping, underpowered designs, and misreported effect sizes, pairing each with pragmatic fixes for both authors and reviewers.

- [Wolfgang Huber on tiny *p*-values](https://www.cell.com/cell-systems/fulltext/S2405-4712(19)30071-7?_returnURL=https%3A%2F%2Flinkinghub.elsevier.com%2Fretrieve%2Fpii%2FS2405471219300717%3Fshowall%3Dtrue). Huber explains why extremely small *p*-values emerge in high-throughput experiments, how to think about multiplicity and effect sizes, and what to report alongside adjusted significance.


<!-- ## exercises {-}

Using the `hawaii_aquifers` data set or the `tequila_chemistry` data set, please complete the following:

1. Choose one analyte and filter the data so only the rows for that analyte are shown.

2. Choose two of the aquifers (or bottles of tequila). Are the mean abundances for your chosen analyte different in these two aquifers? Don't forget to test your data for normality before selecting a statistical test. Use a plot to illustrate whether the means are similar or different. If you wish, you can use the figure caption to help illustrate whether means are significantly different or not. Either way, be sure to describe the tests you ran in your figure caption, and how you interpreted the results of the tests. For example, you should include a statment like "Groups sharing a letter label (a, b) are not significantly different (Games-Howell tests, p > 0.05). Groups with different letters indicate a significant difference (p < 0.05).", or, if you are using asterisks then perhaps something like "Significant differences between groups are indicated by asterisks: \* = p < 0.05, \*\* = p < 0.01 (Kruskal / Dunn tests)."

3. Choose a second analyte, different from the first one you chose. Considering all the aquifers (or all bottles of tequila) in the dataset, do any of them have the same abundance of this analyte? Again, don't forget about normality tests. Use a plot to illustrate your answer. Be sure to describe the tests you ran in your figure caption, and how you interpreted the results of the tests.

4. Repeat #3 above, but switch the type of test used (i.e. use non-parametric if you used parametric for #3 and vice-versa). Compare the *p* values and *p* groups obtained by the two methods. Use a graphic to illustrate this. Why are they different? -->

<!-- end -->


<!-- start regression models -->

# regression models {#regression-models -}

::: {.chapter-card}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/models.png" alt="" width="100%" style="display: block; margin: auto;" />

<div class="cc-title-slot"></div>

**Does one measurement rise or fall with another, and by how much?** Which of several predictors matters most, and does the response rise at the same rate in every group? What value should we expect for a sample whose response was never measured? Regression models answer both kinds of question, those about relationships and those about prediction. Both run through analytical chemistry, from the calibration curve that turns a detector signal into a concentration to studies asking which metabolites track a disease. This chapter fits straight-line models with one predictor and with several, reads what they say about the data, compares slopes between groups, uses a fitted line to predict values for new samples, and checks whether a model can be trusted. The machine learning models chapter builds on the same steps with more flexible models.

[One-page summary (PDF)](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/12_numerical_models.pdf){.cc-btn target="_blank"} [Jump to the chapter summary](#regression-models-summary){.cc-btn .ghost}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/12_numerical_models_flowchart.png" alt="Choosing what to do with a regression model. This decision flowchart starts from what the model is for and ends at the steps for reading, ranking, comparing slopes between groups, or predicting with it, all of which finish with check_model(). Yellow boxes are questions about the analysis and green boxes are recommended steps." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-520)Choosing what to do with a regression model. This decision flowchart starts from what the model is for and ends at the steps for reading, ranking, comparing slopes between groups, or predicting with it, all of which finish with check_model(). Yellow boxes are questions about the analysis and green boxes are recommended steps.</p>
</div>

:::

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","ggplot2","readr","Hmisc","performance","see"], datasets: [{ name: "metabolomics_data", url: "/phylochemistry/sample_data/metabolomics_data.csv" }, { name: "metabolomics_unknown", url: "/phylochemistry/sample_data/metabolomics_unknown.csv" }, { name: "meteorite_fragments", url: "/phylochemistry/sample_data/meteorite_fragments.csv" }], setup: "suppressMessages({library(dplyr); library(ggplot2); library(readr); library(performance)}); metabolomics_data[] <- lapply(metabolomics_data, function(x) Hmisc::impute(x, median(x, na.rm = TRUE)))" };
</script>

## model use {-}

A numerical model has two main uses: inferential and predictive.

- Inferential uses aim to understand and quantify the relationships between variables, focusing on the significance, direction, and strength of these relationships to draw conclusions about the data. When using inferential models we care a lot about the exact inner workings of the model because those inner workings are how we understand relationships between variables.

- Predictive uses are designed with the primary goal of forecasting future outcomes or behaviors based on historical data. When using predictive models we often care much less about the exact inner workings of the model and instead care about accuracy. In other words, it matters less how the model works as long as it is accurate.

The straight-line models in this chapter serve both purposes at once: their inner workings are simple enough to read directly, and they can also be used to predict. More flexible models, whose inner workings are harder to read and which are judged mainly on their predictive accuracy, are the subject of the machine learning chapter.

In this course, we will build models using a function called `buildModel()`. To use it, we give it our data and tell it which sets of values we want to relate. To do that, we need to specify (at least) two things:

- `predictors`: the variables the model uses to make its prediction. They are the variables that go on the right of a formula and, in a plot, on the x axis (a second predictor is usually shown with color or facets). Depending on the model, these could be continuous or categorical variables.

- `response`: the variable that the model should predict. It is the variable that goes on the left of a formula and on the y axis of a plot. Depending on the model, it could be a continuous value (regression) or a category/class (classification).

For model building, we also need to handle missing data. `buildModel()` stops if the data contain any missing values, so one way forward is to impute them, which means filling in each missing value with something. There are many ways to do this; here we use the median value of each column, with the `impute()` function from the `Hmisc` package:


``` r
any(is.na(metabolomics_data))
## [1] TRUE
metabolomics_data[] <- lapply(metabolomics_data, function(x) Hmisc::impute(x, median(x, na.rm = TRUE)))
any(is.na(metabolomics_data))
## [1] FALSE
```

#### concept check {-}

The cells on this page start from a copy of `metabolomics_data` whose missing values have already been filled in this way.

<div class="selfcheck" data-answer="2" data-explain="An inferential use is about understanding the relationship itself: which predictors matter, in which direction, and how strongly. Forecasting new samples or chasing the most accurate predictions are predictive uses, where the inner workings matter less.">
<p class="scq">Self-check: which of these is an inferential use of a model?</p>
<label><input type="radio"> Predicting Valine for patients whose blood has not been measured for it yet</label>
<label><input type="radio"> Choosing whichever model gives the most accurate predictions, however it works inside</label>
<label><input type="radio"> Finding out whether Valine rises or falls with iso-Leucine, and by how much</label>
</div>

<hr>

## single linear regression {-}

We will start with some of the simplest models: linear models. There are a variety of ways to build linear models in R, but we will use `buildModel()`, as mentioned above. First, we will use least squares regression to model the relationship between predictor and response variables. Suppose we want to know if the abundances of iso-Leucine and Valine are related in our metabolomics dataset:


``` r
ggplot(metabolomics_data) +
  geom_point(aes(x = `iso-Leucine`, y = Valine))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-522-1.png" alt="Valine and iso-leucine abundance in patient blood samples. Scatter plot with iso-leucine abundance on the horizontal axis and valine abundance on the vertical axis; the points rise from left to right. Each point is one patient. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-522)Valine and iso-leucine abundance in patient blood samples. Scatter plot with iso-leucine abundance on the horizontal axis and valine abundance on the vertical axis; the points rise from left to right. Each point is one patient. Data: metabolomics_data.</p>
</div>

It looks like there might be a relationship! Let's build a linear regression model and use it inferentially to examine the details of that relationship:


``` r
basic_regression_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = "iso-Leucine",
  response = "Valine"
)
names(basic_regression_model)
## [1] "model_type" "response"   "predictors" "model"     
## [5] "metrics"
```

The output of `buildModel()` holds the model_type, the names of the response and the predictors, the model itself, and the metrics describing the model and its performance. Let's look at the model:


``` r
basic_regression_model$model
## 
## Call:
## lm(formula = formula, data = data, model = TRUE, x = TRUE, y = TRUE, 
##     qr = TRUE)
## 
## Coefficients:
##   (Intercept)  `iso-Leucine`  
##         2.784          0.508
```

This is a linear model stored inside a special object type inside R called an `lm`. These objects can be a bit tricky to work with, but the metrics table makes the important parts easy to reach. Let's look at the metrics:


``` r
basic_regression_model$metrics
##               variable     value    std_err        type
## 1            r_squared 0.4033510         NA   statistic
## 2    total_sum_squares 2.1544636         NA   statistic
## 3 residual_sum_squares 1.2854585         NA   statistic
## 4          (Intercept) 2.7843338 0.24587912 coefficient
## 5        `iso-Leucine` 0.5080279 0.06477162 coefficient
##        p_value  p_value_adj
## 1           NA           NA
## 2           NA           NA
## 3           NA           NA
## 4 4.566690e-19 9.133381e-19
## 5 8.071183e-12 8.071183e-12
```

It shows us the r-squared, the total and residual sum of squares, the intercept (b in y = mx + b), and the coefficient for iso-Leucine (i.e. the slope, m), as well as some other things (we will talk about them in a second). The `type` column separates the two kinds of row, so `filter()` pulls out just the coefficients:


``` r
basic_regression_model$metrics %>%
  filter(type == "coefficient")
##        variable     value    std_err        type
## 1   (Intercept) 2.7843338 0.24587912 coefficient
## 2 `iso-Leucine` 0.5080279 0.06477162 coefficient
##        p_value  p_value_adj
## 1 4.566690e-19 9.133381e-19
## 2 8.071183e-12 8.071183e-12
```

Note that a variable whose name contains a space or a hyphen, like iso-Leucine, is listed in the `variable` column with backticks around it (`` `iso-Leucine` ``), so filtering on `type` is the more reliable way to find a coefficient. The slope here says that for every one-unit increase in iso-Leucine abundance, the model expects Valine abundance to rise by about 0.51.

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/predictwithmodel.png" alt="Using a model to make predictions. A fitted model takes values of the predictor variable and returns the value of the response variable that the model expects for each one." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-527)Using a model to make predictions. A fitted model takes values of the predictor variable and returns the value of the response variable that the model expects for each one.</p>
</div>

We can also use a function called `predictWithModel()` to make predictions using the model. We give it the data we want predictions for and the model. Here we predict a Valine abundance for every patient in the data set, from their iso-Leucine abundance:


``` r
predictions_from_basic_linear_model <- predictWithModel(
  data = metabolomics_data,
  model = basic_regression_model
)

predictions_from_basic_linear_model %>%
  select(`iso-Leucine`, Valine, predicted_Valine) %>%
  head()
## # A tibble: 6 × 3
##   `iso-Leucine` Valine predicted_Valine
##           <dbl>  <dbl>            <dbl>
## 1          3.60   4.48             4.61
## 2          3.97   4.82             4.80
## 3          4.29   4.95             4.96
## 4          3.92   4.72             4.78
## 5          3.69   4.54             4.66
## 6          3.75   4.67             4.69
```

`predictWithModel()` returns the data we gave it with one new column holding the predictions. The column is named after the model's response variable, so here it is `predicted_Valine`. Because we have the measured Valine values in our data set, we can compare the predicted values to the measured values to see how well our model is doing:


``` r
ggplot(predictions_from_basic_linear_model) +
  geom_line(aes(x = `iso-Leucine`, y = predicted_Valine), color = "red") +
  geom_point(aes(x = `iso-Leucine`, y = predicted_Valine), color = "red") +
  geom_point(aes(x = `iso-Leucine`, y = Valine), color = "blue")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-529-1.png" alt="Measured and predicted valine abundance. Scatter plot with iso-leucine abundance on the horizontal axis and valine abundance on the vertical axis; blue points are measured values and the red line and points are the values predicted by a linear model of valine on iso-leucine. Each blue point is one patient. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-529)Measured and predicted valine abundance. Scatter plot with iso-leucine abundance on the horizontal axis and valine abundance on the vertical axis; blue points are measured values and the red line and points are the values predicted by a linear model of valine on iso-leucine. Each blue point is one patient. Data: metabolomics_data.</p>
</div>

Now let's talk about evaluating the quality of our model. For this we need some means of assessing how well our line fits our data. We will use residuals: the distance between each of our points and our line.


``` r
ggplot(predictions_from_basic_linear_model) +
  geom_point(aes(x = `iso-Leucine`, y = Valine)) +
  geom_line(aes(x = `iso-Leucine`, y = predicted_Valine)) +
  geom_segment(aes(x = `iso-Leucine`, y = Valine, xend = `iso-Leucine`, yend = predicted_Valine))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-530-1.png" alt="Residuals of the linear model of valine on iso-leucine. Scatter plot of measured valine against iso-leucine abundance with the model's line; each vertical segment joins a measured value to the model's prediction for it, so its length is that patient's residual. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-530)Residuals of the linear model of valine on iso-leucine. Scatter plot of measured valine against iso-leucine abundance with the model's line; each vertical segment joins a measured value to the model's prediction for it, so its length is that patient's residual. Data: metabolomics_data.</p>
</div>

We can calculate the sum of the squared residuals:


``` r
sum((predictions_from_basic_linear_model$Valine - predictions_from_basic_linear_model$predicted_Valine)^2)
## [1] 1.285459
```

Let's call that the "residual sum of the squares". It is the **noise**: the spread the model leaves unexplained. Does that mean our model is good? On its own, the number cannot tell us; it has to be compared to something. Let's compare it to a super simple model that is just defined by the mean of the response in the data.


``` r
ggplot(metabolomics_data) +
  geom_point(aes(x = `iso-Leucine`, y = Valine)) +
  geom_hline(aes(yintercept = mean(Valine)))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-532-1.png" alt="A mean-only model of valine abundance. Scatter plot of valine against iso-leucine abundance with a horizontal line at the mean valine abundance, the prediction of a model that ignores iso-leucine. Each point is one patient. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-532)A mean-only model of valine abundance. Scatter plot of valine against iso-leucine abundance with a horizontal line at the mean valine abundance, the prediction of a model that ignores iso-leucine. Each point is one patient. Data: metabolomics_data.</p>
</div>

The flat line ignores iso-Leucine, so it misses the rise in Valine that the points show. How much better is our linear model than the flat line model? Let's measure the distance between each point and the flat line:


``` r
ggplot(metabolomics_data) +
  geom_point(aes(x = `iso-Leucine`, y = Valine)) +
  geom_hline(aes(yintercept = mean(Valine))) +
  geom_segment(aes(x = `iso-Leucine`, y = Valine, xend = `iso-Leucine`, yend = mean(Valine)))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-533-1.png" alt="Residuals of the mean-only model of valine abundance. Scatter plot of valine against iso-leucine abundance with a horizontal line at the mean valine abundance; each vertical segment joins a measured value to the mean. Each point is one patient. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-533)Residuals of the mean-only model of valine abundance. Scatter plot of valine against iso-leucine abundance with a horizontal line at the mean valine abundance; each vertical segment joins a measured value to the mean. Each point is one patient. Data: metabolomics_data.</p>
</div>

``` r

sum((metabolomics_data$Valine - mean(metabolomics_data$Valine))^2)
## [1] 2.154464
```

Let's call that the "total sum of the squares", and now we can compare it to our "residual sum of the squares":


``` r
residual_sum_of_squares <- sum(
  (predictions_from_basic_linear_model$Valine - predictions_from_basic_linear_model$predicted_Valine)^2
)
total_sum_of_squares <- sum(
  (metabolomics_data$Valine - mean(metabolomics_data$Valine))^2
)
1 - (residual_sum_of_squares / total_sum_of_squares)
## [1] 0.403351
```

That is our R squared value. It is equal to 1 minus the ratio of the "residual sum of the squares" to the "total sum of the squares". The R squared value can be thought of as:

- The share of the variation in the response explained by the predictor, with the noise holding the rest (the analysis of variance chapter splits that share among several predictors).
- How much better the line of best fit describes the data than the flat line.

Now, let's put it all together and make it pretty:


``` r
library(ggpp)
top <- ggplot(predictions_from_basic_linear_model) +
    geom_line(aes(x = `iso-Leucine`, y = predicted_Valine), color = "red") +
    geom_point(aes(x = `iso-Leucine`, y = predicted_Valine), color = "red") +
    geom_point(aes(x = `iso-Leucine`, y = Valine), color = "blue") +
    annotate(geom = "table",
      x = 3.25,
      y = 5,
      label = list(mutate(select(basic_regression_model$metrics, variable, value), value = signif(value, 3)))
    ) +
    coord_cartesian(ylim = c(4.25,5.25)) +
    theme_bw()

bottom <- ggplot(predictions_from_basic_linear_model) +
  geom_col(
    aes(x = `iso-Leucine`, y = Valine - predicted_Valine),
    width = 0.03, color = "black", position = "dodge", alpha = 0.5
  ) +
  theme_bw()

cowplot::plot_grid(top, bottom, ncol = 1, labels = "AUTO", rel_heights = c(2,1))
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-535-1.png" alt="A linear model of valine abundance on iso-leucine abundance. (A) Scatter plot of measured valine (blue points) and model predictions (red line and points) against iso-leucine abundance, with the model's metrics in an inset table. (B) Bar plot of the residual (measured minus predicted valine) for each patient against iso-leucine abundance. Each point or bar is one patient. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-535)A linear model of valine abundance on iso-leucine abundance. (A) Scatter plot of measured valine (blue points) and model predictions (red line and points) against iso-leucine abundance, with the model's metrics in an inset table. (B) Bar plot of the residual (measured minus predicted valine) for each patient against iso-leucine abundance. Each point or bar is one patient. Data: metabolomics_data.</p>
</div>

#### concept check {-}

Fill in the blank with the variable the model should predict, then press Run to see its coefficients.

<div class="webr-cell"><textarea class="webr-code">basic_regression_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = "iso-Leucine",
  response = "____"
)

basic_regression_model$metrics %>%
  filter(type == "coefficient")</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="The slope is the coefficient on iso-Leucine, about 0.51. It is the change in Valine the model expects for each one-unit increase in iso-Leucine. The intercept, about 2.78, is the Valine the line gives when iso-Leucine is zero, and the share of variation explained is the r-squared, 0.40.">
<p class="scq">Self-check: what does the iso-Leucine coefficient of about 0.51 tell us?</p>
<label><input type="radio"> The model explains about 51% of the variation in Valine</label>
<label><input type="radio"> For each one-unit increase in iso-Leucine, the model expects Valine to rise by about 0.51</label>
<label><input type="radio"> A patient with no iso-Leucine is expected to have a Valine abundance of about 0.51</label>
</div>

<hr>

## predicting with a model {-}

A fitted model is not tied to the data it was built from. It can predict the response for any table that has the same predictor columns, including samples whose response was never measured. That is the predictive use of a model, and it is often the reason for building one.

`metabolomics_unknown` holds measurements from seven new patients. It has every metabolite column that `metabolomics_data` has, so our iso-Leucine model can predict a Valine abundance for each of them. The table has no column identifying the patients, though, so first we number the rows. Because `predictWithModel()` returns the whole table with the prediction added to each row, every prediction stays attached to the patient it belongs to:


``` r
unknown_patients <- metabolomics_unknown %>%
  mutate(patient = row_number())

unknown_predictions <- predictWithModel(
  data = unknown_patients,
  model = basic_regression_model
)
unknown_predictions %>%
  select(patient, `iso-Leucine`, predicted_Valine)
## # A tibble: 7 × 3
##   patient `iso-Leucine` predicted_Valine
##     <int>         <dbl>            <dbl>
## 1       1          3.71             4.67
## 2       2          3.74             4.69
## 3       3          3.50             4.56
## 4       4          3.63             4.63
## 5       5          3.87             4.75
## 6       6          3.67             4.65
## 7       7          3.56             4.59
```

The output is an ordinary table, so the verbs from the wrangling chapter work on it. We can read off the prediction for a single patient:


``` r
unknown_predictions %>%
  filter(patient == 3)
## # A tibble: 1 × 126
##   Pyruvate MethylSuccinate `Phosphoglyceric Acid`
##      <dbl>           <dbl>                  <dbl>
## 1     13.8            15.7                   13.4
## # ℹ 123 more variables: `Glucose 1-phosphate` <dbl>,
## #   `Malonic Acid` <dbl>, `Fumaric Acid` <dbl>,
## #   `Alpha-Ketoglutaric Acid` <dbl>, Sarcosine <dbl>,
## #   Cadaverine <dbl>, `5-Aminovaleric Acid` <dbl>,
## #   Pipecolate <dbl>, Tyramine <dbl>,
## #   `1-Methylhistidine` <dbl>, `isoValeric Acid` <dbl>,
## #   `2-Hydroxyisovaleric Acid` <dbl>, …
```

Or sort the patients by their predicted value, or keep only those predicted to be above some level:


``` r
unknown_predictions %>%
  arrange(desc(predicted_Valine))
## # A tibble: 7 × 126
##   Pyruvate MethylSuccinate `Phosphoglyceric Acid`
##      <dbl>           <dbl>                  <dbl>
## 1     14.2            15.4                   12.9
## 2     13.7            15.4                   13.1
## 3     13.8            15.7                   12.7
## 4     14.1            15.4                   13.4
## 5     13.6            16.0                   14.0
## 6     13.7            15.8                   13.1
## 7     13.8            15.7                   13.4
## # ℹ 123 more variables: `Glucose 1-phosphate` <dbl>,
## #   `Malonic Acid` <dbl>, `Fumaric Acid` <dbl>,
## #   `Alpha-Ketoglutaric Acid` <dbl>, Sarcosine <dbl>,
## #   Cadaverine <dbl>, `5-Aminovaleric Acid` <dbl>,
## #   Pipecolate <dbl>, Tyramine <dbl>,
## #   `1-Methylhistidine` <dbl>, `isoValeric Acid` <dbl>,
## #   `2-Hydroxyisovaleric Acid` <dbl>, …

unknown_predictions %>%
  filter(predicted_Valine > 4.66)
## # A tibble: 3 × 126
##   Pyruvate MethylSuccinate `Phosphoglyceric Acid`
##      <dbl>           <dbl>                  <dbl>
## 1     13.8            15.7                   12.7
## 2     13.7            15.4                   13.1
## 3     14.2            15.4                   12.9
## # ℹ 123 more variables: `Glucose 1-phosphate` <dbl>,
## #   `Malonic Acid` <dbl>, `Fumaric Acid` <dbl>,
## #   `Alpha-Ketoglutaric Acid` <dbl>, Sarcosine <dbl>,
## #   Cadaverine <dbl>, `5-Aminovaleric Acid` <dbl>,
## #   Pipecolate <dbl>, Tyramine <dbl>,
## #   `1-Methylhistidine` <dbl>, `isoValeric Acid` <dbl>,
## #   `2-Hydroxyisovaleric Acid` <dbl>, …
```

A prediction is only as good as the model behind it. This model explains about 40% of the variation in Valine (its r-squared is 0.40), so these predictions are rough. Using more of what was measured is the next step.

#### concept check {-}

Fill in the blank with the name of the column that holds the predictions, then press Run. This cell uses `basic_regression_model` from the previous check, so run that one first.

<div class="webr-cell"><textarea class="webr-code">unknown_patients <- metabolomics_unknown %>%
  mutate(patient = row_number())

unknown_predictions <- predictWithModel(
  data = unknown_patients,
  model = basic_regression_model
)

unknown_predictions %>%
  arrange(desc(____)) %>%
  select(patient, predicted_Valine)</textarea></div>

<div class="selfcheck" data-answer="3" data-explain="Sorted from highest to lowest, patient 5 comes first, with a predicted Valine abundance of about 4.75. Patient 3 has the lowest prediction, about 4.56.">
<p class="scq">Self-check: which of the seven new patients does the model predict to have the highest Valine abundance?</p>
<label><input type="radio"> Patient 1</label>
<label><input type="radio"> Patient 2</label>
<label><input type="radio"> Patient 3</label>
<label><input type="radio"> Patient 5</label>
<label><input type="radio"> Patient 7</label>
</div>

<hr>

## multiple linear regression {-}

Now let's try a multiple linear regression model. This is the same as a simple linear regression model, but with more than one predictor. (Other texts call the predictors independent or explanatory variables, and the response the dependent variable.) Simple linear regression uses one predictor to predict the value of the response, using a linear equation of the form y = mx + b. Multiple linear regression extends this concept to include two or more predictors, with a typical form of y = m1x1 + m2x2 + ... + b. While simple linear regression describes a straight-line relationship between one predictor and the response, multiple linear regression fits a multi-dimensional plane in the variable space, providing a more nuanced picture of how the predictors together influence the response. It can give more accurate predictions, though it also requires more careful consideration of assumptions and of correlations among the predictors themselves. Let's try it with the first 30 metabolites in our data set:


``` r
multiple_predictor_regression_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = colnames(metabolomics_data)[3:32],
  response = "Valine"
)

basic_regression_model$metrics %>% filter(type == "statistic")
##               variable    value std_err      type p_value
## 1            r_squared 0.403351      NA statistic      NA
## 2    total_sum_squares 2.154464      NA statistic      NA
## 3 residual_sum_squares 1.285459      NA statistic      NA
##   p_value_adj
## 1          NA
## 2          NA
## 3          NA
multiple_predictor_regression_model$metrics %>% filter(type == "statistic")
##               variable     value std_err      type p_value
## 1            r_squared 0.8941597      NA statistic      NA
## 2    total_sum_squares 2.1544636      NA statistic      NA
## 3 residual_sum_squares 0.2280290      NA statistic      NA
##   p_value_adj
## 1          NA
## 2          NA
## 3          NA
```

The 30-predictor model explains far more of the variation in Valine than the iso-Leucine model does (an r-squared of 0.89 against 0.40). Comparing each model's predictions with the measured values shows the same thing:


``` r
library(cowplot)
model_comparison_data <- metabolomics_data %>%
  mutate(
    single_predictor_predicted_Valine = predictWithModel(
      data = metabolomics_data,
      model = basic_regression_model
    )$predicted_Valine,
    multiple_predictor_predicted_Valine = predictWithModel(
      data = metabolomics_data,
      model = multiple_predictor_regression_model
    )$predicted_Valine
  )

plot1 <- ggplot(model_comparison_data) +
  geom_point(aes(x = Valine, y = single_predictor_predicted_Valine))

plot2 <- ggplot(model_comparison_data) +
  geom_point(aes(x = Valine, y = multiple_predictor_predicted_Valine))

plot_grid(plot1, plot2, nrow = 1, labels = "AUTO")
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-540-1.png" alt="Predicted against measured valine abundance for two linear models. (A) Predictions of the single-predictor model (iso-leucine only). (B) Predictions of the 30-predictor model. In each scatter plot measured valine abundance is on the horizontal axis and predicted valine abundance on the vertical axis; points on a diagonal line would be perfect predictions. Each point is one patient. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-540)Predicted against measured valine abundance for two linear models. (A) Predictions of the single-predictor model (iso-leucine only). (B) Predictions of the 30-predictor model. In each scatter plot measured valine abundance is on the horizontal axis and predicted valine abundance on the vertical axis; points on a diagonal line would be perfect predictions. Each point is one patient. Data: metabolomics_data.</p>
</div>

#### concept check {-}

Fill in the blank with the metric that measures how much of the variation in Valine a model explains, then press Run.

<div class="webr-cell"><textarea class="webr-code">multiple_predictor_regression_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = colnames(metabolomics_data)[3:32],
  response = "Valine"
)

multiple_predictor_regression_model$metrics %>%
  filter(variable == "____")</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="The 30-predictor model has an r-squared of about 0.89, against 0.40 for the iso-Leucine model, so across these 93 patients it accounts for far more of the variation in Valine. A higher r-squared does not show that any one predictor causes the change, and the model still has an intercept.">
<p class="scq">Self-check: what does the higher r-squared of the 30-predictor model tell us?</p>
<label><input type="radio"> Together, the 30 predictors account for much more of the variation in Valine across these patients than iso-Leucine does alone</label>
<label><input type="radio"> Every one of the 30 predictors has a strong effect on Valine</label>
<label><input type="radio"> The 30-predictor model no longer needs an intercept</label>
</div>

<hr>

### which predictors matter most {-}

Once a model has several predictors, a natural question is which of them drives the prediction. The metrics table reports a coefficient, a standard error and a p-value for every predictor:

- Coefficient value: its magnitude and sign describe the expected change in the response when that predictor increases by one unit while all the other predictors are held constant.
- `p_value` (or `p_value_adj`, adjusted for testing many predictors at once) is the p-value from testing whether that predictor's coefficient is different from zero. Small p-values highlight predictors that are likely to matter after accounting for the rest.

It is tempting to rank the predictors by the size of their coefficients, but a coefficient is measured in the units of its own predictor, so raw coefficients cannot be compared with each other. Let's see what goes wrong, with a model of Valine built from four metabolites:


``` r
four_predictor_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = c("Phenylalanine", "2-Aminoadipate", "Tryptophan", "Propionate"),
  response = "Valine"
)

four_predictor_model$metrics %>%
  filter(type == "coefficient", variable != "(Intercept)") %>%
  arrange(desc(abs(value)))
##           variable      value    std_err        type
## 1    Phenylalanine 0.29172653 0.11152694 coefficient
## 2       Tryptophan 0.16871686 0.05478670 coefficient
## 3 `2-Aminoadipate` 0.15155542 0.03409275 coefficient
## 4       Propionate 0.05636311 0.03146305 coefficient
##        p_value  p_value_adj
## 1 1.047614e-02 0.0314284247
## 2 2.765831e-03 0.0110633260
## 3 2.548435e-05 0.0001274218
## 4 7.666589e-02 0.1533317727
```

Phenylalanine has by far the largest coefficient. But Phenylalanine barely varies from patient to patient: its standard deviation is about 0.12, against about 0.4 for 2-Aminoadipate and Propionate. A one-unit change in Phenylalanine is therefore an enormous change, far bigger than anything seen in the data, so its coefficient is large simply because its unit is large.

The fix is to put every predictor on the same footing before fitting, by scaling each one to a mean of zero and a standard deviation of one (scaling is introduced in the distances and scaling chapter). `buildModel()` does this when given `scale_variance = TRUE`, the same argument `runMatrixAnalysis()` uses. It scales the numeric predictors only, never the response, so each coefficient then means "the change in the response for a one-standard-deviation change in this predictor", which can be compared across predictors:


``` r
scaled_four_predictor_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = c("Phenylalanine", "2-Aminoadipate", "Tryptophan", "Propionate"),
  response = "Valine",
  scale_variance = TRUE
)

scaled_four_predictor_model$metrics %>%
  filter(type == "coefficient", variable != "(Intercept)") %>%
  arrange(desc(abs(value)))
##           variable      value    std_err        type
## 1 `2-Aminoadipate` 0.05963571 0.01341519 coefficient
## 2       Tryptophan 0.03906281 0.01268470 coefficient
## 3    Phenylalanine 0.03416658 0.01306187 coefficient
## 4       Propionate 0.02383590 0.01330569 coefficient
##        p_value  p_value_adj
## 1 2.548435e-05 0.0001019374
## 2 2.765831e-03 0.0082974945
## 3 1.047614e-02 0.0209522831
## 4 7.666589e-02 0.0766658864
```

After scaling, 2-Aminoadipate has the largest coefficient and Phenylalanine drops to third. The scaled ranking also agrees with the p-values, where 2-Aminoadipate has the smallest. Three further points:

- The intercept is left out of the ranking with `variable != "(Intercept)"`. It is not a measurement but the model's baseline (after scaling it is simply the mean Valine abundance), so it does not belong in a list of predictors.
- In a linear model, scaling changes the units of the coefficients, not the fit. Both models have the same r-squared, and they make the same predictions for new patients:


``` r
four_predictor_model$metrics %>% filter(variable == "r_squared")
##    variable     value std_err      type p_value p_value_adj
## 1 r_squared 0.5278067      NA statistic      NA          NA
scaled_four_predictor_model$metrics %>% filter(variable == "r_squared")
##    variable     value std_err      type p_value p_value_adj
## 1 r_squared 0.5278067      NA statistic      NA          NA

predictWithModel(data = metabolomics_unknown, model = four_predictor_model)$predicted_Valine
## [1] 4.788360 4.740230 4.642298 4.793729 4.820495 4.648666
## [7] 4.617385
predictWithModel(data = metabolomics_unknown, model = scaled_four_predictor_model)$predicted_Valine
## [1] 4.788360 4.740230 4.642298 4.793729 4.820495 4.648666
## [7] 4.617385
```

- `scale_variance` is `FALSE` by default, so coefficients come back in the units the predictors were measured in, the form needed when a slope is itself the answer (the change in signal per unit of concentration on a calibration curve, for example). Turn it on to compare which predictor matters most, and leave it off to read coefficients in real units. Either model can make predictions: a model built with `scale_variance = TRUE` stores the mean and standard deviation of each predictor in the data it was built on, and `predictWithModel()` scales a new table with those same values, so the new table goes in as measured. (Scaling the columns by hand with `mutate(across(c(...), scale))` before `buildModel()` gives the same coefficients, but that model then needs every new table scaled with the original data's means and standard deviations, a step that is easy to get wrong.)

#### concept check {-}

Fill in the blank with the value that makes `buildModel()` scale the predictors, then press Run to rank them.

<div class="webr-cell"><textarea class="webr-code">scaled_four_predictor_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = c("Phenylalanine", "2-Aminoadipate", "Tryptophan", "Propionate"),
  response = "Valine",
  scale_variance = ____
)

scaled_four_predictor_model$metrics %>%
  filter(type == "coefficient", variable != "(Intercept)") %>%
  arrange(desc(abs(value)))</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Phenylalanine varies very little between patients (a standard deviation of about 0.12), so a one-unit change in it is far larger than anything in the data and its raw coefficient is large for that reason alone. Once every predictor is scaled, 2-Aminoadipate has the largest coefficient and Phenylalanine drops to third.">
<p class="scq">Self-check: why does Phenylalanine have the largest coefficient in the model built on the raw, unscaled predictors?</p>
<label><input type="radio"> It has the strongest effect on Valine of the four predictors</label>
<label><input type="radio"> It has the smallest p-value of the four predictors</label>
<label><input type="radio"> It barely varies between patients, so one unit of it is a very large change</label>
</div>

<hr>

## comparing slopes between groups {-}

The predictors so far have all been numbers. A model can also take a categorical predictor, a column that names a group, and that opens up a common question: does the response rise with a predictor at the same rate in every group? Consider the elements of the periodic table. Density increases with atomic mass, but an element that is a gas at room temperature is about a thousand times less dense than a solid of similar mass, so one line through all of the elements would describe none of them well.

To give each group its own line, we describe the model with a formula instead of `predictors` and `response`. A formula puts the response on the left of a `~` and the predictors on the right, the same way as in the comparing groups chapter. Joining two predictors with `*` gives each group its own intercept and its own slope, while joining them with `+` would give each group its own intercept but force every group to share one slope (parallel lines). Elements whose density or state is not recorded are filtered out first, because `buildModel()` stops on missing values:


``` r
elements <- periodic_table %>%
  filter(!is.na(density_g_per_mL), !is.na(state_at_RT))

state_model <- buildModel(
  data = elements,
  model_type = "linear_regression",
  formula = density_g_per_mL ~ atomic_mass_rounded * state_at_RT
)

state_model$metrics %>% filter(variable == "r_squared")
##    variable     value std_err      type p_value p_value_adj
## 1 r_squared 0.6360092      NA statistic      NA          NA
```


``` r
predictWithModel(data = elements, model = state_model) %>%
  ggplot(aes(x = atomic_mass_rounded, color = state_at_RT)) +
    geom_point(aes(y = density_g_per_mL)) +
    geom_line(aes(y = predicted_density_g_per_mL)) +
    theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-545-1.png" alt="Density rises with atomic mass for solids but barely at all for gases. Scatter plot with atomic mass on the horizontal axis and density in g/mL on the vertical axis; color shows each element's state at room temperature (g, gas; l, liquid; s, solid), and each line is the fit for one state from a linear model with an atomic mass by state interaction. Each point is one element. Data: periodic_table." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-545)Density rises with atomic mass for solids but barely at all for gases. Scatter plot with atomic mass on the horizontal axis and density in g/mL on the vertical axis; color shows each element's state at room temperature (g, gas; l, liquid; s, solid), and each line is the fit for one state from a linear model with an atomic mass by state interaction. Each point is one element. Data: periodic_table.</p>
</div>

Each state now has its own line. To ask which slopes differ from which, we pass the model to `tukeyTest()` and name the numeric predictor whose slope should be compared with `slopes_of`. The Tukey test compares the slopes of every pair of groups and corrects the p-values for the number of comparisons, much as the comparing groups chapter's tests do for means. Piping the result into `pGroups()` gives each group a letter, as before, along with its slope (`estimate`) and that slope's standard error:


``` r
state_model %>%
  tukeyTest(slopes_of = "atomic_mass_rounded") %>%
  pGroups()
##   treatment group spaced_group     estimate     std_err
## g         g     a           a  4.163966e-05 0.017065239
## l         l    ab           ab 8.599834e-02 0.043044343
## s         s     b            b 5.772680e-02 0.005833263
```

The letters read exactly as they do for means: groups that share a letter do not have significantly different slopes. Solids gain about 0.058 g/mL of density for every extra unit of atomic mass, while the slope for gases is indistinguishable from zero on this scale, and the two do not share a letter. The liquids share a letter with both. Only two elements (bromine and mercury) are liquid at room temperature, and two points pin down a slope very loosely, as the large standard error shows, so the test cannot tell their slope apart from either of the others.

#### concept check {-}

Fill in the blank with the predictor whose slope should be compared between find sites, then press Run.

<div class="webr-cell"><textarea class="webr-code">site_model <- buildModel(
  data = meteorite_fragments,
  model_type = "linear_regression",
  formula = density_g_per_cm3 ~ iron_percent * find_site
)

site_model %>%
  tukeyTest(slopes_of = "____") %>%
  pGroups()</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Every find site gets the letter a, so no two sites have significantly different slopes: density rises by about 0.06 g/cm3 per percent of iron wherever the fragments were found. Sharing a letter is about the slopes, not the densities themselves, and a shared letter means the test found no difference, not that it proved the slopes identical.">
<p class="scq">Self-check: every find site gets the same letter. What does that tell us?</p>
<label><input type="radio"> The test found no evidence that density rises with iron at a different rate at any of the sites</label>
<label><input type="radio"> The fragments from every site have the same average density</label>
<label><input type="radio"> The model failed to find a relationship between iron and density</label>
</div>

<hr>

## assessing regression models {-}

There are three aspects of a regression model that we should check on, to make sure the model isn't violating any assumptions that we make when declaring the model to be valid:

1. Residual-based assumptions. These checks are specifically about the behavior of residuals, which are the differences between observed values and model predictions. This group includes:

    - Linearity: examines if residuals show a random scatter around zero, indicating a linear relationship between the predictors and the response variable. Patterns or curves in this plot may indicate that the model does not adequately capture the true relationship, suggesting potential non-linearity.

    - Homoscedasticity (homogeneity of variance): looks at the spread of residuals to confirm that variance is consistent across fitted values. In other words, the spread of the residuals should be uniform regardless of the fitted values. To assess homoscedasticity, residuals are plotted against fitted values. A horizontal band of residuals indicates that the variance is consistent, supporting the homoscedasticity assumption. Conversely, patterns such as a funnel shape, where residuals spread out or contract as fitted values increase, suggest heteroscedasticity, indicating that the variance of errors changes with the level of the predictors.

    - Normality of residuals: assesses whether residuals follow a normal distribution, which matters for statistical inference in regression. To check this characteristic, a quantile-quantile (Q-Q) plot is used, where the residuals are plotted against a theoretical normal distribution. If the residuals are normally distributed, the points will align closely along a straight line. Significant deviations from this line indicate departures from normality, which may affect the reliability of statistical inferences drawn from the model.

2. Predictor relationships. This check pertains to relationships among the predictor variables themselves, rather than their relationship with the response variable. In this case:

    - Collinearity: assesses multicollinearity, which occurs when predictors are highly correlated with each other. This can lead to inflated variances of regression coefficients, making it challenging to attribute effects to individual predictors. This check helps ensure that predictors are independent enough to provide clear, interpretable results for each variable's influence on the response.

3. Model fit and influence. These checks look at the overall fit of the model and assess if specific data points have undue influence on the model's results. This group includes:

    - Posterior predictive check: this checks if model predictions align well with observed data, indicating a good overall fit. While not directly a residual analysis, it's a comprehensive check for how well the model captures data patterns.

    - Influential observations: identifies data points that might disproportionately affect the model. High-leverage points can distort model estimates, so it's important to verify that no single observation is overly influential.

We can assess all of these using:


``` r
multiple_regression_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = colnames(metabolomics_data)[3:10],
  response = "Valine"
)

library(performance)
check_model(multiple_regression_model$model)
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-547-1.png" alt="Diagnostic checks for a linear model of valine abundance on eight metabolites. Panels produced by check_model(): a posterior predictive check comparing the distribution of observed and model-predicted valine; linearity and homogeneity of variance, each plotting residuals against fitted values; influential observations, plotting standardized residuals against leverage; collinearity, showing the variance inflation factor of each predictor; and normality of residuals as a quantile-quantile plot. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-547)Diagnostic checks for a linear model of valine abundance on eight metabolites. Panels produced by check_model(): a posterior predictive check comparing the distribution of observed and model-predicted valine; linearity and homogeneity of variance, each plotting residuals against fitted values; influential observations, plotting standardized residuals against leverage; collinearity, showing the variance inflation factor of each predictor; and normality of residuals as a quantile-quantile plot. Data: metabolomics_data.</p>
</div>

#### concept check {-}

Fill in the blank with the part of the `buildModel()` output that holds the fitted model, then press Run. Drawing the six panels takes about ten seconds.

<div class="webr-cell"><textarea class="webr-code">multiple_regression_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = colnames(metabolomics_data)[3:10],
  response = "Valine"
)

check_model(multiple_regression_model$____)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="A funnel means the residuals spread out (or close in) as the fitted values change, so the variance of the errors is not constant. That is heteroscedasticity, a failure of the homogeneity-of-variance check. Collinearity is about the predictors being correlated with each other, and normality is judged on the Q-Q plot.">
<p class="scq">Self-check: in a plot of residuals against fitted values, the residuals form a funnel that widens to the right. Which assumption does that call into question?</p>
<label><input type="radio"> That the predictors are not strongly correlated with each other</label>
<label><input type="radio"> That the variance of the residuals is the same across fitted values</label>
<label><input type="radio"> That the residuals follow a normal distribution</label>
</div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

[]{#regression-models-summary}

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/12_numerical_models.pdf){.summary-pdf target="_blank"}

Building a regression model starts with what it is for. An **inferential** use reads the coefficients, their p-values and r-squared to describe how the response relates to the predictors; a **predictive** use applies the model to a table whose response was never measured. Four decisions follow. **How many predictors:** more can explain more of the variation, as r-squared shows. **Whether to scale:** build with `scale_variance = TRUE` before ranking coefficients by size, and leave it off to read them in real units. The fit and the predictions are the same either way. **Whether slopes differ between groups:** join the predictor and the group with `*`, not `+` (one shared slope), then compare the slopes with `tukeyTest(slopes_of = )`. **Whether to trust it:** check the residuals, the predictors and any influential points with `check_model()`.

| Function or step | What it is for | What we set or vary |
|---|---|---|
| `Hmisc::impute()` | filling in missing values, because `buildModel()` stops on any | the fill value (here each column's median) |
| `buildModel()` | fitting a model | `data`, `model_type = "linear_regression"`, `predictors` (one or more), `response`; or a `formula`, `response ~ predictor * group` |
| `$model`, `$metrics` | the fitted model, and a table of its r-squared, coefficients and p-values | `filter(type == "coefficient")`, `filter(type == "statistic")`, `filter(variable == "r_squared")` |
| `predictWithModel()` | predictions for any table with the same predictor columns, returned as that table with a new `predicted_<response>` column | `data`, and `model` (the whole `buildModel()` output) |
| `buildModel(scale_variance = TRUE)` | giving the numeric predictors a mean of 0 and a standard deviation of 1 before comparing coefficients, with `predictWithModel()` scaling new data to match | `TRUE` to rank predictors, `FALSE` (the default) for coefficients in real units |
| `arrange(desc(abs(value)))` | ranking coefficients by size | drop the intercept first with `variable != "(Intercept)"` |
| `tukeyTest(slopes_of = )`, `pGroups()` | which groups' slopes differ in a model built with `*`; letters and each group's slope | `slopes_of`, the numeric predictor whose slope is compared |
| `check_model()` | diagnostic panels: posterior predictive check, linearity, equal variance, normal residuals, collinearity, influential points | given `model$model` |


<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/regression/diamonds/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/regression/diamonds/cover.png" alt="The Water Master cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/regression/diamonds/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Water Master</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Regression &middot; slopes, predicting with a model + ranking scaled predictors</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">You are the new water master of a diamond town on the desert plateau, and the season&rsquo;s first string of gravel barges waits at the foot of the lock flight. Work them up to the reservoir before the evening fog closes in, and decide along the way which newly surveyed gravel pits are worth mining.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/regression/dunes/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/regression/dunes/cover.png" alt="Low Water cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/regression/dunes/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Low Water</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Regression &middot; slopes, predicting with a model + ranking scaled predictors</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">It is October 1928, the diamond town&rsquo;s water runs out in December, and the last wagon train is leaving across the desert. Win a rope, sled down the dunes to the tidal flats, and find out whether the town was right to give up on its stranded water steamer.</div>
</div>
</div>
</div>

<hr>

## further reading {-}

- [performance R package](https://github.com/easystats/performance). Provides simple tools to evaluate statistical model quality, checking things like fit, overparameterization, and assumption violations across mixed-effects, Bayesian, and many other model types.

- [Understand ridge regression and hyperparameter selection](https://gallantlab.org/voxelwise_tutorials/notebooks/shortclips/04_understand_ridge_regression.html). Explains why ridge regression stabilizes coefficients when predictors are correlated, shows how the penalty trades bias for variance, and demonstrates hyperparameter selection via cross-validation.

- [Ridge, Lasso, and Elastic Net Tutorial](https://rpubs.com/jmkelly91/881590). Covers how elastic net blends ridge and lasso behavior to handle collinearity while allowing variable selection, with tuning tips and interpretability notes in an applied workflow.

- [Regularization Techniques](https://allmodelsarewrong.github.io/regular.html). Frames PLSR and other regularization methods in the broader context of dimension reduction for predictive modeling, emphasizing latent components and when to prefer each approach.

<!-- end regression models -->

<!-- start embedding models -->


# analysis of variance {#anova -}

::: {.chapter-card}

<!-- TODO cover image: no title plate exists yet for this chapter. When one does, add the usual chunk here:
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/<name>.png" alt="" width="100%" style="display: block; margin: auto;" />
-->

<div class="cc-title-slot"></div>

**How much of the variation does each factor explain?** Designed experiments rarely vary one thing at a time: a field trial crosses fertilizers with crop varieties, a metabolomics study crosses treatments with genotypes, and samples are run in batches on different days. Analysis of variance splits the spread in a set of measurements into a part explained by each factor and a part left over, the noise, then asks whether each factor explains more than noise alone would, what share of the variation it explains, and whether two factors simply add up or depend on each other. This chapter treats ANOVA as a question asked of a fitted linear model: one factor, its rank-based counterpart, reading the ANOVA table, checking the model, and then two factors and their interaction. It then turns to variants of ANOVA, with particular attention to PERMANOVA, which makes the same split for a whole chemical profile at once, and closes by naming the designs a laboratory often meets: blocks, covariates and repeated measures.

[One-page summary (PDF)](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/12b_anova.pdf){.cc-btn target="_blank"} [Jump to the chapter summary](#anova-summary){.cc-btn .ghost}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/12b_anova_flowchart.png" alt="Choosing an analysis of variance. This decision flowchart starts from what was measured in each sample and ends at the function to run and the row of the table to read first. Yellow boxes are questions about the design and the data and green boxes are recommended steps." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-582)Choosing an analysis of variance. This decision flowchart starts from what was measured in each sample and ends at the function to run and the row of the table to read first. Yellow boxes are questions about the design and the data and green boxes are recommended steps.</p>
</div>

:::

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","ggplot2","readr"], datasets: [{ name: "hawaii_aquifers", url: "/phylochemistry/sample_data/hawaii_aquifers.csv" }, { name: "fertilizer_trial", url: "/integrated_bioanalytics/data/fertilizer_trial.csv" }], setup: "suppressMessages({library(dplyr); library(ggplot2); library(readr)}); K_data <- dplyr::filter(hawaii_aquifers, analyte == 'K'); nacl <- dplyr::filter(hawaii_aquifers, analyte %in% c('Na', 'Cl'), aquifer_code %in% c('aquifer_1', 'aquifer_2', 'aquifer_3', 'aquifer_4'))" };
</script>

## ANOVA is a linear model {-}

The comparing groups chapter asked whether groups differ, and which pairs. ANOVA asks a broader question: of all the variation in a set of measurements, how much is explained by each factor in the experiment, and how do those factors combine?

The central idea of ANOVA is that the spread in a set of measurements can be split into parts. Spread here means a **sum of squares**: each measurement's distance from the grand mean (the average of every measurement), squared, and added up. Some of the spread lies between groups: the group averages sit away from the grand mean. The rest lies within groups: each measurement scatters around its own group's average. That leftover spread is the **noise**, the variation the groups do not explain. If the groups truly do not differ, the between-group part should be about the size the noise alone would produce. Divided by its number of free values (explained below), each part becomes a variance: the **variance between groups** and the **variance within groups**. The F statistic is the first divided by the second, and a large F means the groups differ by more than noise would allow.

The instrument below builds that split one row at a time, on 30 plants of three species. Press the numbered buttons in order: each draws the distances its row adds up, then fills in the row of the table. The columns are the ones `anovaTest()` prints, and the next sections explain each of them. Every row of the table is built from distances like these, an idea the PERMANOVA section at the end of the chapter carries from one measurement to a whole profile.

<div class="anova-instrument" data-config="/integrated_bioanalytics/data/anova_instrument_one_factor.json"></div>

This is the same machinery as the regression chapter, where the r-squared was the share of the total sum of squares a model explains. An ANOVA is a linear model whose predictors are categories rather than numbers (a categorical predictor in an ANOVA is usually called a **factor**). The formula is written the same way: the response on the left of the `~`, the predictors on the right. That connection is what lets ANOVA grow beyond a single factor: anything a linear model can include (a second factor, an interaction, a numeric predictor) can appear in an ANOVA too. It also means the work can be organized the same way throughout this chapter: build the model once with `buildModel()` and a formula, as in the regression chapter's section on comparing slopes between groups, then ask that one model questions with `anovaTest()` and, for a single factor, `gamesHowellTest()`.

#### concept check {-}

The same 30 plants are in `fertilizer_trial`. Fill in the blank with the factor the instrument grouped the plants by, then press Run and compare the table with the instrument's.

<div class="webr-cell"><textarea class="webr-code">fertilizer_trial %>%
  buildModel(
    model_type = "linear_regression",
    formula = height_cm ~ ____
  ) %>%
  anovaTest()</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="F is the variance between groups (how far the group averages sit from the grand mean) divided by the variance within groups (the noise: how far measurements sit from their own group's average), each a spread divided by its free values. If the groups do not really differ, the two are about the same size and F is near 1.">
<p class="scq">Self-check: an ANOVA on potassium in ten aquifers gives a large F. What does that say?</p>
<label><input type="radio"> Potassium varies a lot within each aquifer</label>
<label><input type="radio"> Every aquifer differs from every other aquifer</label>
<label><input type="radio"> The aquifer averages differ from one another by much more than the noise within aquifers would produce</label>
</div>

<hr>

### one factor {-}

Using the potassium data from the comparing groups chapter, we build a model of abundance by aquifer, and a one-way ANOVA on it asks whether the aquifers differ at all:


``` r
K_model <- buildModel(
  data = K_data,
  model_type = "linear_regression",
  formula = abundance ~ aquifer_code
)

K_model %>%
  anovaTest()
##           term sum_of_squares free_values variance    F
## 1 aquifer_code          150.4           9   16.710 9.49
## 2        noise          169.2          96    1.762   NA
## 3        total          319.6         105       NA   NA
##          p share
## 1 3.28e-10 0.471
## 2       NA 0.529
## 3       NA 1.000
```

A pretty small p-value! Under the null hypothesis that all aquifers have the same mean, observing differences at least this extreme would be very unlikely, so we have evidence that at least one mean differs. The `share` column says how much: aquifer explains about 47% of the variation in potassium, and the remaining 53% is noise. The next section reads the rest of the table.

The ANOVA does not say which aquifers differ. That is the job of the Games-Howell test from the comparing groups chapter, which accepts the same model and returns the same letters as `gamesHowellTest(abundance ~ aquifer_code)` on the data:


``` r
K_model %>%
  gamesHowellTest() %>%
  pGroups()
##             treatment  group spaced_group estimate
## aquifer_1   aquifer_1  abcde       abcde  2.325000
## aquifer_10 aquifer_10 abcdef       abcdef 2.328571
## aquifer_2   aquifer_2     af       a    f 3.766667
## aquifer_3   aquifer_3     bd        b d   2.700000
## aquifer_4   aquifer_4      c         c    1.170588
## aquifer_5   aquifer_5     ce         c e  1.450000
## aquifer_6   aquifer_6    abf       ab   f 4.308333
## aquifer_7   aquifer_7      f            f 5.022222
## aquifer_8   aquifer_8  abcde       abcde  2.200000
## aquifer_9   aquifer_9     de          de  1.975758
##               std_err
## aquifer_1  0.43469338
## aquifer_10 0.76180059
## aquifer_2  0.10219806
## aquifer_3  0.15275252
## aquifer_4  0.06228770
## aquifer_5  0.06454972
## aquifer_6  0.57412098
## aquifer_7  0.52566830
## aquifer_8  0.25166115
## aquifer_9  0.22717927
```

Each aquifer gets its letters, its mean (`estimate`) and the standard error of that mean (`std_err`). The standard errors differ a great deal from aquifer to aquifer, because the Games-Howell test uses each group's own spread rather than the variance within groups, the single pooled estimate of the noise that the ANOVA uses. Aquifers 4 and 5, whose wells agree closely, have small standard errors and are told apart from several others, while aquifer 10, whose seven wells scatter widely, shares a letter with every other aquifer.

What the ANOVA adds is a single answer to "is there any difference at all?" and the share of the variation the factor explains. The ANOVA and the Games-Howell test can disagree. An ANOVA can be significant while no single pair is, for example when two groups together sit above a third but neither does on its own, and a Games-Howell test can occasionally flag a pair when the overall ANOVA is not significant. They are answering different questions.

#### concept check {-}

Magnesium was measured in the same wells. Fill in the blank with the predictor that sorts the wells into aquifers, then press Run.

<div class="webr-cell"><textarea class="webr-code">Mg_model <- buildModel(
  data = filter(hawaii_aquifers, analyte == "Mg"),
  model_type = "linear_regression",
  formula = abundance ~ ____
)

Mg_model %>%
  anovaTest()</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="The share column is each row's sum of squares as a share of the total. A share of 0.53 on the aquifer row means aquifer explains roughly half of the variation in magnesium, and the noise row holds the other half. It says nothing about how many aquifers differ, or by how much in percent; which aquifers differ is a question for the Games-Howell test.">
<p class="scq">Self-check: the magnesium ANOVA gives the aquifer row a share of 0.53. What does that mean?</p>
<label><input type="radio"> Aquifer explains roughly half of the variation in magnesium</label>
<label><input type="radio"> About half of the aquifers differ significantly from the others</label>
<label><input type="radio"> Magnesium is 53% higher in some aquifers than in others</label>
</div>

<hr>

### reading the ANOVA table {-}

`anovaTest()` prints one row for each term in the model, then a row for the noise and a row for the total. Read the total row first: it holds all of the spread in the response, and every other row is a part of it. Reading across a row:

- `sum_of_squares` is the spread the row accounts for. The rows above the total add up to the total.
- `free_values` is the row's degrees of freedom, explained below.
- `variance` is the sum of squares divided by the free values: the spread per free value. On a factor's row this is the **variance between groups**; on the noise row it is the **variance within groups**.
- `F` is the row's variance divided by the noise variance (the variance within groups).
- `p` is how often noise alone would give an F this large.
- `share` is the row's sum of squares as a share of the total: the **share of the variation explained**. Every row's share except the total's adds up to 1, and the noise row's share is the part left unexplained.

**Free values are what is left once the values the model fixes are spoken for.** Each measurement starts out free to take any value. The total row is measured from the grand mean, and once the grand mean is fixed, one measurement is spoken for: knowing the grand mean and all the other measurements pins down the last one. So the 106 potassium measurements leave 105 free values. A factor works the same way on its group means. The ten aquifer means must average out to the grand mean, so once nine of them are known, the tenth is spoken for, which leaves 10 − 1 = 9 free. The noise gets whatever is left: 105 − 9 = 96. Each kind of row has a fixed rule:

| Row of the table | Free values |
|---|---|
| total | the number of measurements − 1 (the grand mean speaks for one) |
| a factor with *k* groups | *k* − 1 (the grand mean speaks for one group mean) |
| a numeric predictor | 1 (one slope) |
| an interaction between two terms | the free values of the two terms multiplied together |
| noise | whatever is left: the total's free values minus every other row's |

Free values matter because every value a term is free to set lets the model bend toward the data a little, so even a factor with no real effect picks up some spread by chance: on average, about as much per free value as the noise holds. Dividing by free values turns each spread into a variance, and F compares a row's variance with the noise variance. Aquifer accounts for 150.4 units of spread over 9 free values, a variance between groups of 16.7; the noise holds 169.2 over 96, a variance within groups of 1.76; so F = 16.7 / 1.76 = 9.5. A term with no real effect gives an F near 1 however many free values it has, which is what lets terms of different sizes be compared on the same scale. The noise's free values matter too: the more there are, the better the noise variance is estimated, and the more the F can be trusted.

Because F is a ratio per free value, it is evidence that a term matters, not a measure of how much it matters: a factor with many groups can explain a great deal of variation and still have a modest F. How much it matters is the `share` column. Aquifer accounts for 150.4 of the 319.6 units of total spread, a share of 0.47, so aquifer explains about 47% of the variation in potassium and 53% is noise. With a single factor, the share is exactly the r-squared from the regression chapter.

#### concept check {-}

Fill in the blank so the table works out the noise's free values from the rules above, then press Run and compare the result with the `free_values` column of the ANOVA table.

<div class="webr-cell"><textarea class="webr-code">K_data %>%
  summarize(n = n(), groups = n_distinct(aquifer_code)) %>%
  mutate(total_free = n - 1, aquifer_free = groups - 1, noise_free = total_free - ____)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="The 24 plots leave 24 − 1 = 23 free values once the grand mean is spoken for. The four fertilizer means leave 4 − 1 = 3 free, since the grand mean speaks for one of them, and the noise gets what is left: 23 − 3 = 20.">
<p class="scq">Self-check: a trial compares four fertilizers with six plots each. How many free values do the fertilizer row and the noise row have?</p>
<label><input type="radio"> fertilizer 4, noise 24</label>
<label><input type="radio"> fertilizer 3, noise 20</label>
<label><input type="radio"> fertilizer 3, noise 23</label>
</div>

<hr>

### the Kruskal test {-}

The rank-based cousin of the ANOVA is the Kruskal test. It is the Wilcox test extended to more than two groups: it pools every value from every group, ranks them all together, and asks whether the groups' average ranks differ by more than chance would allow. It behaves much like an ANOVA run on the ranks, which is why it does not need normally distributed data. It answers only the "any difference at all?" question for a single factor, and which groups differ is then a question for the Dunn test from the comparing groups chapter. Rank-based versions of the designs in the rest of this chapter do exist, but they are more specialized and are not covered here.


``` r
K_data %>%
  kruskalTest(abundance ~ aquifer_code)
## # A tibble: 1 × 6
##   .y.           n statistic    df             p method      
## * <chr>     <int>     <dbl> <int>         <dbl> <chr>       
## 1 abundance   106      55.9     9 0.00000000807 Kruskal-Wal…
```

#### concept check {-}

Fill in the blank with the rank-based test of whether potassium differs among the aquifers, then press Run.

<div class="webr-cell"><textarea class="webr-code">K_data %>%
  ____(abundance ~ aquifer_code)</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="Like the ANOVA, the Kruskal test answers only whether any of the groups differ, here on ranks rather than raw values, so it does not need normally distributed data. Which groups differ is the job of the Dunn test, and the Kruskal test does not handle two factors.">
<p class="scq">Self-check: when is the Kruskal test the right choice?</p>
<label><input type="radio"> To find which pairs of groups differ</label>
<label><input type="radio"> To test two factors and their interaction</label>
<label><input type="radio"> To ask whether any of several groups differ, when the data within groups are not normal</label>
</div>

<hr>

### checking the model {-}

An ANOVA makes the same assumptions as the linear models in the regression chapter, and they are all assumptions about the noise: each measurement's distance from its group mean (which `check_model()` calls a residual) should be roughly normal and have a similar spread in every group, and the measurements should be independent. The `check_model()` habit from the regression chapter applies here unchanged:


``` r
library(performance)
check_model(K_model$model)
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-586-1.png" alt="Diagnostic checks for the one-way ANOVA model of potassium by aquifer. Panels produced by check_model(): a posterior predictive check comparing the distribution of observed and model-predicted potassium; linearity and homogeneity of variance, each plotting residuals against fitted values (one vertical stripe per aquifer); influential observations, plotting standardized residuals against leverage; and normality of residuals as a quantile-quantile plot. Data are from the hawaii_aquifers dataset." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-586)Diagnostic checks for the one-way ANOVA model of potassium by aquifer. Panels produced by check_model(): a posterior predictive check comparing the distribution of observed and model-predicted potassium; linearity and homogeneity of variance, each plotting residuals against fitted values (one vertical stripe per aquifer); influential observations, plotting standardized residuals against leverage; and normality of residuals as a quantile-quantile plot. Data are from the hawaii_aquifers dataset.</p>
</div>

Unequal spreads matter most to the ANOVA's F, which compares every term with one variance within groups, pooled across all the groups. The Games-Howell test used above to find which groups differ already judges each pair on its own two spreads, so it does not depend on this assumption. When the spreads clearly differ between groups, a Welch ANOVA is the unequal-variance counterpart of the ANOVA, and the rank-based Kruskal test is another way out for a single factor.

#### concept check {-}

<div class="selfcheck" data-answer="2" data-explain="The homogeneity-of-variance panel plots residuals against fitted values. If the stripes for some groups are much taller than for others, the groups have different spreads, which breaks the ANOVA's assumption that one pooled noise variance fits every group.">
<p class="scq">Self-check: in the residuals-against-fitted-values panel, some aquifers' stripes are far taller than others. Which assumption does that call into question?</p>
<label><input type="radio"> That the measurements are independent</label>
<label><input type="radio"> That the factor has an effect</label>
<label><input type="radio"> That every group has a similar spread</label>
</div>

<hr>

## two factors and interactions {-}

Many experiments vary more than one thing at once: a treatment and a genotype, a fertilizer and a soil type, an analyte and a site. A two-way ANOVA splits the spread into a part for each factor, a part for their **interaction**, and the noise, and asks whether the two interact, meaning whether the effect of one factor depends on the level of the other.

The instrument below adds a second factor to the 30 plants: half of each species was given fertilizer. After the species row, the fertilizer row draws how far each fertilizer mean sits from the grand mean. The interaction row then asks where each species-and-fertilizer combination would sit if fertilizer did the same for every species (the dashed lines), and draws how far each real combination sits from there. The noise is now each plant's distance from its own combination's mean, and it is far smaller than in the one-factor table, because the fertilizer and interaction rows now explain spread that used to count as noise.

<div class="anova-instrument" data-config="/integrated_bioanalytics/data/anova_instrument_two_factors.json"></div>

As an example in real data, consider sodium and chloride in four of the aquifers:


``` r
nacl <- hawaii_aquifers %>%
  filter(analyte %in% c("Na", "Cl"),
         aquifer_code %in% c("aquifer_1", "aquifer_2", "aquifer_3", "aquifer_4"))

nacl_model <- buildModel(
  data = nacl,
  model_type = "linear_regression",
  formula = abundance ~ analyte * aquifer_code
)

nacl_model %>%
  anovaTest()
##                   term sum_of_squares free_values variance
## 1              analyte           7031           1   7031.0
## 2         aquifer_code          22050           3   7349.0
## 3 analyte:aquifer_code           3845           3   1282.0
## 4                noise          32940          68    484.4
## 5                total          65860          75       NA
##       F        p share
## 1 14.51 3.02e-04 0.107
## 2 15.17 1.17e-07 0.335
## 3  2.65 5.60e-02 0.058
## 4    NA       NA 0.500
## 5    NA       NA 1.000
```

The `*` in the formula asks for both factors and their interaction. The table has one row for each, then the noise and the total, and the free values still follow the rules: the 76 measurements leave 75 once the grand mean is spoken for, analyte (two levels) takes 1, aquifer (four levels) takes 3, the interaction takes 1 × 3 = 3, and the noise keeps the remaining 68. Analyte explains about 11% of the variation (chloride is more abundant than sodium overall) and aquifer about 33%. The interaction row asks whether the gap between chloride and sodium is the same in every aquifer. It explains about 6% of the variation, and its p-value is 0.056, just above the usual threshold, so the evidence that the gap changes from aquifer to aquifer is suggestive but not conclusive. An interaction plot shows what the row is testing: one line per analyte across the aquifers. Parallel lines mean no interaction; lines that converge, diverge or cross mean the effect of one factor depends on the other.


``` r
nacl %>%
  group_by(aquifer_code, analyte) %>%
  summarize(mean_abundance = mean(abundance)) %>%
  ggplot(aes(x = aquifer_code, y = mean_abundance, color = analyte, group = analyte)) +
    geom_point(size = 3) +
    geom_line() +
    theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-588-1.png" alt="Chloride and sodium in four Hawaiian aquifers. Interaction plot of mean abundance (y axis) for each aquifer (x axis), with one line and color per analyte; each point is the mean of all wells sampled in that aquifer. The gap between chloride and sodium is wide in aquifer 2 and narrow in aquifer 4, which is what the interaction term in the two-way ANOVA tests. Data are from the hawaii_aquifers dataset." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-588)Chloride and sodium in four Hawaiian aquifers. Interaction plot of mean abundance (y axis) for each aquifer (x axis), with one line and color per analyte; each point is the mean of all wells sampled in that aquifer. The gap between chloride and sodium is wide in aquifer 2 and narrow in aquifer 4, which is what the interaction term in the two-way ANOVA tests. Data are from the hawaii_aquifers dataset.</p>
</div>

The interaction row is not "the two factors together". It holds only the extra spread explained by letting the effect of one factor differ across the levels of the other, on top of what the two factors explain on their own. Most of the explaining is usually done by the factors themselves, so the interaction row often has the smallest share, and that is expected. When an interaction is real, though, the main effects on their own can mislead: "the treatment raises yield" is not a useful summary if it raises yield in one soil and lowers it in another. Read the interaction row first.

#### concept check {-}

Fill in the blank with the symbol that asks for both factors and their interaction, then press Run and find the interaction row.

<div class="webr-cell"><textarea class="webr-code">nacl_model <- buildModel(
  data = nacl,
  model_type = "linear_regression",
  formula = abundance ~ analyte ____ aquifer_code
)

nacl_model %>%
  anovaTest()</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Parallel lines mean the gap between the two analytes is the same in every aquifer, so the effect of one factor does not depend on the other: no interaction. Lines that converge, diverge or cross are what an interaction looks like.">
<p class="scq">Self-check: in an interaction plot, the lines for the two analytes run parallel across the aquifers. What does that suggest?</p>
<label><input type="radio"> Neither factor has an effect</label>
<label><input type="radio"> There is no interaction: the gap between the analytes is the same in every aquifer</label>
<label><input type="radio"> There is a strong interaction between analyte and aquifer</label>
</div>

<hr>

## whole profiles: PERMANOVA {-}

Many analyses in chemistry measure many things in every sample: a GC-MS profile of dozens of compounds, a metabolomics panel, the major ions in a water sample. The question is then often about the whole profile: does treatment change the leaf chemistry, do two sites have different water? Running a separate ANOVA on every compound multiplies the number of tests and still never answers the question about the profile as a whole. MANOVA extends ANOVA to several responses, but it assumes they are jointly normal, which chemical profiles rarely are. **PERMANOVA** (permutational multivariate analysis of variance) makes the same split as an ANOVA, with two changes: it measures spread as **distances between samples' profiles**, the distances from the distances and scaling chapter, and it gets its p-value by **shuffling the group labels** instead of reading it off the F distribution.

The instrument below uses the same 30 plants as before, now with two compounds, limonene and pinene, measured in a leaf extract from each one. Two compounds keep each plant's profile drawable as a point; a real profile has many more, and every distance is then measured across all of them at once. The total spread is every plant's squared distance from the grand center (the center of all 30 profiles), and each factor's row is how far its group centers sit from the grand center. Switching the spread to "between every pair" gives the same total from the distances between plants alone, with no center needed, which is why PERMANOVA can work with any distance, including Bray-Curtis. The last button shuffles the labels.

<div class="permanova-instrument" data-config="/integrated_bioanalytics/data/permanova_instrument_two_factors.json"></div>

The shuffling is the new idea. If species made no difference to the profile, the species labels would be arbitrary, and dealing them out to the plants at random would make the species row stand out from the noise about as much as the real labels do. Shuffling 999 times and counting how often a shuffle does at least as well gives the p-value: (that count + 1) ÷ (999 + 1). It needs no assumption about the shape of the data, and it has two consequences worth knowing: the p-value changes slightly from run to run, and it can never be smaller than 1 ÷ (number of shuffles + 1), so with 999 shuffles the smallest possible value is 0.001.

`permanovaTest()` runs the analysis and prints the same columns as `anovaTest()`. It takes the data and a formula directly, with no `buildModel()` step first: a PERMANOVA fits no model to a single response, it splits the distances between the samples' profiles, so there is nothing to build beforehand, and the distance to use is one of its own arguments. For data with one row per sample and one column per compound, the compounds go on the left of the formula inside `cbind()`:




``` r
fertilizer_trial %>%
  permanovaTest(cbind(limonene, pinene) ~ species * fertilizer)
##                 term sum_of_squares free_values variance
## 1            species         2847.0           2  1424.00
## 2         fertilizer          337.8           1   337.80
## 3 species:fertilizer          152.1           2    76.07
## 4              noise          473.6          24    19.73
## 5              total         3811.0          29       NA
##       F     p share
## 1 72.15 0.001 0.747
## 2 17.12 0.001 0.089
## 3  3.85 0.021 0.040
## 4    NA    NA 0.124
## 5    NA    NA 1.000
```

Species explains about 75% of the variation in the leaf profile and fertilizer about 9%. The interaction explains about 4%, and its p-value (around 0.03, varying a little from run to run) suggests that fertilizer does not shift every species' profile the same way: in the instrument, fertilizer raises limonene in species A and, even more, in species B, and leaves species C almost where it was. PERMANOVA is ANOVA carried out on distances, and with a single response the two agree exactly. The distance between two plants' limonene values, squared, is just the squared difference between them, so splitting those distances gives the same sums of squares, free values, variances, F values and shares as the linear model. Only p differs, because one comes from shuffling and the other from the F distribution:


``` r
buildModel(
  data = fertilizer_trial,
  model_type = "linear_regression",
  formula = limonene ~ species * fertilizer
) %>%
  anovaTest()
##                 term sum_of_squares free_values variance
## 1            species         1749.0           2   874.60
## 2         fertilizer          320.1           1   320.10
## 3 species:fertilizer          151.3           2    75.63
## 4              noise          265.2          24    11.05
## 5              total         2486.0          29       NA
##       F        p share
## 1 79.15 2.71e-11 0.704
## 2 28.97 1.58e-05 0.129
## 3  6.84 4.45e-03 0.061
## 4    NA       NA 0.107
## 5    NA       NA 1.000

fertilizer_trial %>%
  permanovaTest(limonene ~ species * fertilizer)
##                 term sum_of_squares free_values variance
## 1            species         1749.0           2   874.60
## 2         fertilizer          320.1           1   320.10
## 3 species:fertilizer          151.3           2    75.63
## 4              noise          265.2          24    11.05
## 5              total         2486.0          29       NA
##       F     p share
## 1 79.15 0.001 0.704
## 2 28.97 0.001 0.129
## 3  6.84 0.006 0.061
## 4    NA    NA 0.107
## 5    NA    NA 1.000
```

For a single response, `buildModel()` with `anovaTest()` remains the route to use: it gives an exact p, and the same model then answers the follow-up questions (which groups differ, and whether the noise looks the way the test assumes). PERMANOVA earns its place when the response is a whole profile.

Most of the course's data sets are long, with one row per measurement, like `hawaii_aquifers`, where each well's water chemistry is spread over nine rows, one per analyte. `permanovaTest()` takes long data directly: the value column goes on the left of the formula, `profile =` names the column that says which compound (or analyte) each row holds, and `sample =` names the column or columns that identify a sample. Five well names in this data set are each used for two wells at different positions, so a well is identified here by its name and its position together. Dissolved solids is left out because it is a total that overlaps the other analytes, and bicarbonate because it was not measured in 64 of the wells, and every sample needs the full profile:


``` r
hawaii_aquifers %>%
  filter(!analyte %in% c("dissolved_solids", "HCO3")) %>%
  permanovaTest(
    abundance ~ aquifer_code,
    profile = "analyte",
    sample = c("well_name", "longitude", "latitude"),
    distance = "bray"
  )
##           term sum_of_squares free_values variance    F
## 1 aquifer_code          4.259           9  0.47320 9.59
## 2        noise          4.739          96  0.04936   NA
## 3        total          8.997         105       NA   NA
##       p share
## 1 0.001 0.473
## 2    NA 0.527
## 3    NA 1.000
```

The choice of distance matters here just as it did in the distances and scaling chapter. With Euclidean distance on the raw abundances, the ions that vary most from well to well dominate every distance (chloride alone accounts for over 60% of the total spread and sodium for about a fifth), and aquifer explains about 34% of the variation; with Bray-Curtis, which compares the composition of the water, it explains about 47%. One caution applies to every PERMANOVA: a significant result can also come from groups that differ only in how spread out they are, not in where their profiles sit, and the risk is highest when the groups are very different in size. The aquifers here range from 3 to 33 wells and do differ in spread, so this result is best read as "the aquifers' water chemistry differs", in position, in spread, or both. A PCA plot of the profiles, colored by group (dimensional reduction chapter), shows which.

#### concept check {-}

Fill in the blank with the distance that compares the composition of the water, then press Run and compare the share with the one from Euclidean distance (the default, if the `distance` line is deleted).

<div class="webr-cell"><textarea class="webr-code">hawaii_aquifers %>%
  filter(!analyte %in% c("dissolved_solids", "HCO3")) %>%
  permanovaTest(
    abundance ~ aquifer_code,
    profile = "analyte",
    sample = c("well_name", "longitude", "latitude"),
    distance = "____"
  )</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="Each shuffle deals the group labels out to the samples at random, which is what the data would look like if the groups made no difference. The p-value is the share of shuffles that make the factor stand out from the noise at least as much as the real labels do, so a p of 0.001 from 999 shuffles means no shuffle did as well.">
<p class="scq">Self-check: PERMANOVA's p-value for a factor is 0.001, from 999 shuffles. What does that mean?</p>
<label><input type="radio"> 0.1% of the variation in the profile is explained by the factor</label>
<label><input type="radio"> None of the 999 shuffled labelings made the factor stand out from the noise as much as the real labels did</label>
<label><input type="radio"> The profiles are normally distributed within each group</label>
</div>

<hr>

## other designs {-}

The same model-then-table approach covers several designs that come up in laboratory work. They are named here so they can be recognized; each has its own literature.

- **Blocking.** Samples run on different days, plates or instrument batches can shift by batch alone. A **block** is a factor that is not of interest but adds variation; including it, as in `response ~ treatment + batch`, moves that variation out of the noise and makes the factor of interest easier to detect.
- **Adjusting for a covariate (ANCOVA).** When groups also differ in a numeric variable that affects the response, such as plant size, adding it to the formula, `response ~ treatment + plant_size`, compares the groups at the same value of the covariate. With `*` instead of `+`, the model gives each group its own slope, which is the comparing-slopes analysis from the regression chapter.
- **Repeated measures.** When the same subject is measured more than once (the same plant over several weeks, the same patient before and after a treatment), the measurements are not independent, and treating them as if they were overstates the evidence. These designs need a mixed model, which tracks which measurements belong to which subject.

#### concept check {-}

<div class="selfcheck" data-answer="0" data-explain="Each leaf is measured four times, so the 48 measurements are not 48 independent units of evidence. Treating them as independent overstates the evidence; a repeated-measures (mixed model) design tracks which measurements come from which leaf.">
<p class="scq">Self-check: twelve leaves are each measured on four days, giving 48 measurements. Why is a one-way ANOVA on all 48 a problem?</p>
<label><input type="radio"> The four measurements of each leaf are not independent, so the test overstates the evidence</label>
<label><input type="radio"> An ANOVA needs at least 100 measurements</label>
<label><input type="radio"> Day is a numeric predictor, so ANOVA cannot use it</label>
</div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>
<script type="module">import { mountAll } from "/escape_rooms/shared/anova_instrument.js?v=5"; mountAll();</script>
<script type="module">import { mountAll } from "/escape_rooms/shared/permanova_instrument.js?v=2"; mountAll();</script>

## practice {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/anova/harvest/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/anova/harvest/cover.png" alt="Harvest Home cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/anova/harvest/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Harvest Home</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">ANOVA &middot; several one-factor models, interactions and PERMANOVA &middot; ungraded practice</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">Harvest Home is the world we play together in class, and you can also play it on your own. Each station hands you a fresh task, from comparing one-factor ANOVAs to reading an interaction to running a PERMANOVA on a mineral profile: build the model, read the share column, and choose the answer. Nothing is graded, so take as many tasks as you like, and if a task stumps you, Show me opens a worked answer after your first wrong try.</div>
</div>
</div>
</div>

<hr>

[]{#anova-summary}

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/12b_anova.pdf){.summary-pdf target="_blank"}

An ANOVA splits the spread in a response (its sum of squares) into the part each term explains and the part left over, the noise. **Build the model, then ask it questions:** fit it once with a formula (response on the left, factors on the right, `*` for an interaction), read the ANOVA table, then, for a single factor, use the Games-Howell test on the same model to find which groups differ. **Read the table from the total row:** each row's free values are what is left once the values the model fixes are spoken for (the grand mean speaks for one measurement, a factor with *k* groups keeps *k* − 1, an interaction multiplies its terms', and the noise gets the rest). A row's variance is its sum of squares per free value (between groups on a factor's row, within groups on the noise row), F is that variance over the variance within groups, so it is evidence that a term matters, and `share` is how much: the row's share of the variation explained, with every row's share adding up to 1. **With two factors, read the interaction row first:** if it is real, a main effect alone can mislead, and an interaction plot shows how. **Check the model** before trusting it: noise roughly normal with a similar spread in every group, and measurements independent (repeated measurements of one subject need a mixed model). For a single factor with non-normal data, use the Kruskal test, then the Dunn test. **For a whole profile, use PERMANOVA** (p from shuffled labels; a difference in spread alone can also make it significant).

| Function | What it is for | How it is used in this chapter |
|---|---|---|
| `buildModel(formula = )` | fitting the model the ANOVA is read from | `response ~ factor`, or `response ~ factor_1 * factor_2` for an interaction, with `model_type = "linear_regression"` |
| `anovaTest()`, `permanovaTest()` | the ANOVA table: a row per term, then noise and total, with `sum_of_squares`, `free_values`, `variance`, `F`, `p` and `share` | piped after the model; for a whole profile, `permanovaTest(cbind(...) ~ factors)` on the data |
| `gamesHowellTest()`, `pGroups()` | which groups differ, as letters, using each group's own spread | piped after the same one-factor model |
| `kruskalTest(abundance ~ aquifer_code)` | rank-based test of any difference, one factor | on the data, followed by `dunnTest()` |
| `check_model()` | diagnostic panels for the noise (residuals) | given `model$model` |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/anova/cellars/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/anova/cellars/cover.png" alt="Shut In cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/anova/cellars/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Shut In</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">ANOVA &middot; one factor, ranking factors by share + interactions + PERMANOVA &middot; two players</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">The staff of Rothamsted Experimental Station have gone home for the long weekend, and a storm has cut the power. One of you is locked in the cellars and the other is on the main floor of the house. Finish the hay-trial report by testing the Director&rsquo;s two claims, find out where an average misleads, and work out where the old service passage runs.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/anova/glasshouses/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/anova/glasshouses/cover.png" alt="The Last Train cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/anova/glasshouses/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">The Last Train</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">ANOVA &middot; one factor, ranking factors by share + interactions + PERMANOVA</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">A storm has brought down the power line at Rothamsted, every electric clock on the station has stopped, and you have a report to finish before the morning train to London. Test the Director&rsquo;s claim that soil makes no difference to the barley, then find out how late you really are.</div>
</div>
</div>
</div>

<hr>

## further reading {-}

- [Common statistical tests are linear models](https://lindeloev.github.io/tests-as-linear/). Jonas Lindeløv shows that the t-test, one- and two-way ANOVA and ANCOVA are all the same linear model with different predictors, with R code side by side. It is the clearest account of the idea this chapter is built on.

- [Analysis of variance and blocking](https://www.nature.com/articles/nmeth.3005). Martin Krzywinski and Naomi Altman's short *Nature Methods* column (2014) explains the between- and within-group split behind F, and how a blocking factor removes nuisance variation from the noise.

- [Two-way anova](https://www.biostathandbook.com/twowayanova.html). John McDonald's *Handbook of Biological Statistics* walks through two-way designs with and without replication, what an interaction test does, and why main effects can mislead when an interaction is present.

- [A new method for non-parametric multivariate analysis of variance](https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x). Marti Anderson's paper in *Austral Ecology* (2001) introduced PERMANOVA: the split of a distance matrix into the parts each factor explains, and a p-value from shuffling the labels.

- [Interaction analysis in emmeans](https://cran.r-project.org/web/packages/emmeans/vignettes/interactions.html). The vignette for the package the course uses to compare slopes between groups shows how to follow up an interaction: comparisons within each level of the other factor, interaction plots, and comparing slopes between groups.


<!-- start classification models -->

# classification models {#classification-models -}

::: {.chapter-card}

<!-- TODO cover image: no title plate exists yet for this chapter. When one does, add the usual chunk here:
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/<name>.png" alt="" width="100%" style="display: block; margin: auto;" />
-->

<div class="cc-title-slot"></div>

**Does this unknown sample belong to group A or group B?** Many laboratory questions have two possible answers rather than a number: does a blood sample point to the presence of a disease or not, will a batch pass inspection or not, is a wine one that tasters will rate as excellent or poor? Classification models answer questions of this kind. For each sample they estimate the probability that the answer is yes, and the user defines a cut-off that turns that probability into a call. This chapter builds a classification model from one predictor and then from several, uses it to make calls for samples the model was never shown as it was built, shows how to determine which predictors matter most, and illustrates how to judge how well a set of calls hold up, including coverage of common pitfalls in model metrics.

[One-page summary (PDF)](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/12d_classification.pdf){.cc-btn target="_blank"} [Jump to the chapter summary](#classification-models-summary){.cc-btn .ghost}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/12d_classification_flowchart.png" alt="Choosing a classification analysis. This decision flowchart starts from the kind of response being predicted and ends at the functions to run and the results to read. Yellow boxes are questions about the response and the goal of the analysis and green boxes are recommended steps." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-612)Choosing a classification analysis. This decision flowchart starts from the kind of response being predicted and ends at the functions to run and the results to read. Yellow boxes are questions about the response and the goal of the analysis and green boxes are recommended steps.</p>
</div>

:::

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","ggplot2","readr"], datasets: [{ name: "wine_quality", url: "/phylochemistry/sample_data/wine_quality.csv" }], setup: "suppressMessages({library(dplyr); library(ggplot2); library(readr)}); red_wines <- wine_quality %>% filter(type == 'red') %>% mutate(wine = row_number(), excellent = ifelse(quality_score >= 7, 'yes', 'no'), record = ifelse(row_number() %% 4 == 0, 'held back', 'training')); training_wines <- filter(red_wines, record == 'training'); held_back_wines <- filter(red_wines, record == 'held back')" };
</script>

## from numbers to categories {-}

The regression chapter predicted numbers: a Valine abundance, a density, and so forth. However, many questions instead have a response that is a category, and the simplest case is a category with two values, yes or no. A model that predicts a category is a **classification model**.

This chapter works with the red wines in the `wine_quality` dataset. Each wine has a set of chemical measurements (its alcohol content, its acidity, its sulfur dioxide, its density, and so on) and a `quality_score` given by a panel of tasters. We will call a wine excellent if it scored 7 or more, and store that as a column of yes and no. We also give each wine a number, so that any one of them can be found again later:


``` r
red_wines <- wine_quality %>%
  filter(type == "red") %>%
  mutate(
    wine = row_number(),
    excellent = ifelse(quality_score >= 7, "yes", "no")
  )

red_wines %>%
  group_by(excellent) %>%
  summarize(n = n())
## # A tibble: 2 × 2
##   excellent     n
##   <chr>     <int>
## 1 no         1382
## 2 yes         217
```

Of the 1,599 red wines, 217 are excellent, about one in seven. So "yes" is the rare answer here. The concept of one category being rare will come back at the end of the chapter.

At this point one may ask: why not simply use the regression chapter's tools? A linear model needs a number for its response, so we could code each excellent wine as 1 and every other wine as 0, then fit a straight line of that number against alcohol content:


``` r
red_wines_as_numbers <- red_wines %>%
  mutate(excellent_number = ifelse(excellent == "yes", 1, 0))

straight_line_model <- buildModel(
  data = red_wines_as_numbers,
  model_type = "linear_regression",
  predictors = "alcohol",
  response = "excellent_number"
)
```

A prediction from this line is meant to be read as the chance that a wine is excellent. Let's see what the line predicts across a range of alcohol contents, from a weak 4% up to the 22% of a strong port:


``` r
alcohol_range <- data.frame(alcohol = seq(4, 22, by = 0.5))

straight_line_predictions <- predictWithModel(
  data = alcohol_range,
  model = straight_line_model
)

straight_line_predictions %>%
  summarize(
    lowest = min(predicted_excellent_number),
    highest = max(predicted_excellent_number)
  )
## # A tibble: 1 × 2
##   lowest highest
##    <dbl>   <dbl>
## 1 -0.705    1.65
```


``` r
ggplot() +
  geom_point(data = red_wines_as_numbers, aes(x = alcohol, y = excellent_number), alpha = 0.1) +
  geom_line(data = straight_line_predictions, aes(x = alcohol, y = predicted_excellent_number), color = "red") +
  geom_hline(yintercept = c(0, 1), linetype = "dashed") +
  theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-616-1.png" alt="A straight line fitted to a yes/no response runs outside the range a probability can take. Scatter plot with alcohol content (percent by volume) on the horizontal axis and whether a red wine is excellent, coded 1 for yes and 0 for no, on the vertical axis; each point is one wine, drawn faintly so that overlapping wines show as darker marks. The red line is a linear model of the 0/1 code on alcohol, carried out from 4 to 22 percent alcohol, and the dashed lines mark 0 and 1. Data: wine_quality, red wines only." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-616)A straight line fitted to a yes/no response runs outside the range a probability can take. Scatter plot with alcohol content (percent by volume) on the horizontal axis and whether a red wine is excellent, coded 1 for yes and 0 for no, on the vertical axis; each point is one wine, drawn faintly so that overlapping wines show as darker marks. The red line is a linear model of the 0/1 code on alcohol, carried out from 4 to 22 percent alcohol, and the dashed lines mark 0 and 1. Data: wine_quality, red wines only.</p>
</div>

The line above has to pass through a cloud of 0s and 1s, and what it predicts is a number, not a category. In the middle, a reading such as 0.4 is unclear: does it mean the wine is probably not excellent, or that it has a 40% chance of being excellent? It’s hard to say. Worse, a straight line has no floor and no ceiling: extrapolated out from 4 to 22 percent alcohol, it falls below 0 at the weak end and goes past 1 at the strong end (no wine in the table is that strong, but a model should ideally still give a sensible answer), and neither of those values can be interpreted at all. The fix is a model built to give a probability and operate appropriately at extreme values: its predictions need to bend into an S-shape, close to 0 at one end, close to 1 at the other, and never beyond either, so a prediction of 0.4 means a 40% chance that the wine is excellent. That model is **logistic regression**, and it takes the yes/no column itself as its response, with no recoding to numbers. A logistic regression model predicts the probability of one of the two values. For a column of "yes" and "no", `buildModel()` always models "yes"; for a column of `TRUE` and `FALSE` it models `TRUE`; for any other pair of words it models whichever comes second in alphabetical order. That is why the response columns in this chapter are written as yes and no.

#### concept check {-}

Fill in the blank with the lowest tasters' score that counts as excellent, then press Run to count the excellent red wines.

<div class="webr-cell"><textarea class="webr-code">red_wines <- wine_quality %>%
  filter(type == "red") %>%
  mutate(excellent = ifelse(quality_score >= ____, "yes", "no"))

red_wines %>%
  group_by(excellent) %>%
  summarize(n = n())</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="A probability has to lie between 0 and 1, but a straight line keeps rising (or falling) for ever, so far enough along the predictor it predicts values below 0 or above 1. Logistic regression bends its predictions into an S-shape that stays between 0 and 1.">
<p class="scq">Self-check: why is a straight line a poor model for a yes/no response coded as 1 and 0?</p>
<label><input type="radio"> A straight line cannot be fitted to a response that only takes two values</label>
<label><input type="radio"> Its predictions are meant to be probabilities, but a straight line runs below 0 and above 1</label>
<label><input type="radio"> A straight line always predicts exactly 0 or exactly 1</label>
</div>

<hr>

## a model from one predictor {-}

Whenever we want to use a model to make predictions, we need to remember, at the outset, the way in which we estimate the accuracy of our predictions: (i) hold back some of the data and exclude it from training, then (ii) use that held back set to test how well the model does on data (wines, in the case of our example here) it was never shown. So, our data table needs a column saying which wines are used for building (the **training** wines) and which are **held back** for the test. Here, every fourth wine is held back:


``` r
red_wines <- red_wines %>%
  mutate(record = ifelse(row_number() %% 4 == 0, "held back", "training"))

training_wines <- red_wines %>%
  filter(record == "training")

held_back_wines <- red_wines %>%
  filter(record == "held back")
```

Marking the split with a column, rather than drawing rows at random each time, means everyone who runs this code holds back exactly the same wines and gets exactly the same answers. In many datasets (including the ones in this chapter's exercises) the column comes with the data, and the only step is the `filter()`. The held-back wines are the **test set**, and from here on every model is built on `training_wines` alone.

A logistic regression model is built with `buildModel()`, the same function as in the regression chapter, with `model_type = "logistic_regression"`. The predictors and the response are named exactly as before, and the response is the yes/no column:


``` r
alcohol_model <- buildModel(
  data = training_wines,
  model_type = "logistic_regression",
  predictors = "alcohol",
  response = "excellent"
)

alcohol_model$metrics %>%
  filter(type == "coefficient")
##      variable      value    std_err        type
## 1 (Intercept) -13.471603 0.96287892 coefficient
## 2     alcohol   1.077528 0.08584569 coefficient
##        p_value  p_value_adj
## 1 1.770001e-44 3.540002e-44
## 2 3.879808e-36 3.879808e-36
```

How does `buildModel()` choose the curve? For each training wine, a candidate curve gives a probability to what actually happened: its probability of yes for an excellent wine, and one minus that for any other wine. Multiplying these probabilities across all the training wines gives the curve's **likelihood**, and `buildModel()` keeps the curve with the highest likelihood (the maximum-likelihood fit). It plays the part that least squares played for a straight line in the regression chapter: the best curve is the one under which the data we actually saw are most probable.

The alcohol coefficient is positive, so the model's probability that a wine is excellent rises with its alcohol content. (Logistic regression coefficients are measured on a scale called the log-odds, not in probability units, so we read their sign and, after scaling, their size, rather than translating them into a change in probability.)

`predictWithModel()` works just as it did for regression, and adds two columns to whatever table it is given. **`probability_yes`** is the model's probability that the response is "yes", and **`predicted_class`** is the call the model makes from it, yes or no:


``` r
alcohol_predictions <- predictWithModel(
  data = training_wines,
  model = alcohol_model
)

alcohol_predictions %>%
  select(wine, alcohol, excellent, probability_yes, predicted_class) %>%
  head()
## # A tibble: 6 × 5
##    wine alcohol excellent probability_yes predicted_class
##   <int>   <dbl> <chr>               <dbl> <chr>          
## 1     1     9.4 no                 0.0341 no             
## 2     2     9.8 no                 0.0516 no             
## 3     3     9.8 no                 0.0516 no             
## 4     5     9.4 no                 0.0341 no             
## 5     6     9.4 no                 0.0341 no             
## 6     7     9.4 no                 0.0341 no
```

To read the probability for one wine, filter for it:


``` r
alcohol_predictions %>%
  filter(wine == 10) %>%
  select(wine, alcohol, probability_yes)
## # A tibble: 1 × 3
##    wine alcohol probability_yes
##   <int>   <dbl>           <dbl>
## 1    10    10.5           0.104
```

Predicting across a range of alcohol contents shows the S-shape that the straight line could not give:


``` r
alcohol_curve <- predictWithModel(
  data = data.frame(alcohol = seq(8, 15, by = 0.1)),
  model = alcohol_model
)

ggplot() +
  geom_point(data = training_wines, aes(x = alcohol, y = ifelse(excellent == "yes", 1, 0)), alpha = 0.1) +
  geom_line(data = alcohol_curve, aes(x = alcohol, y = probability_yes), color = "blue") +
  theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-621-1.png" alt="A logistic regression model keeps its predicted probabilities between 0 and 1. Scatter plot with alcohol content (percent by volume) on the horizontal axis and the probability that a red wine is excellent on the vertical axis; each faint point is one training wine, placed at 1 if it is excellent and at 0 if it is not, and the blue line is the probability predicted by a logistic regression model of excellence on alcohol. Data: wine_quality, red wines in the training set." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-621)A logistic regression model keeps its predicted probabilities between 0 and 1. Scatter plot with alcohol content (percent by volume) on the horizontal axis and the probability that a red wine is excellent on the vertical axis; each faint point is one training wine, placed at 1 if it is excellent and at 0 if it is not, and the blue line is the probability predicted by a logistic regression model of excellence on alcohol. Data: wine_quality, red wines in the training set.</p>
</div>

#### concept check {-}

Fill in the blank with the model type that predicts a yes/no response, then press Run to read the probability for wine 10.

<div class="webr-cell"><textarea class="webr-code">alcohol_model <- buildModel(
  data = training_wines,
  model_type = "____",
  predictors = "alcohol",
  response = "excellent"
)

predictWithModel(data = training_wines, model = alcohol_model) %>%
  filter(wine == 10) %>%
  select(wine, alcohol, probability_yes)</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="probability_yes is the model's estimate of how likely the response is to be yes for that wine, given its predictors. It is not the share of all the wines in the table that are excellent, and it is not a call: the call is in predicted_class.">
<p class="scq">Self-check: a wine has a probability_yes of 0.3. What does that mean?</p>
<label><input type="radio"> 30% of the red wines are excellent</label>
<label><input type="radio"> The model has called this wine excellent</label>
<label><input type="radio"> Given its alcohol content, the model puts the chance that this wine is excellent at 0.3</label>
</div>

<hr>

## several predictors, and predicting held-back cases {-}

Alcohol is one of many measurements in the table. As with multiple regression, a classification model can use several predictors at once, we just name them all at build time:


``` r
wine_model <- buildModel(
  data = training_wines,
  model_type = "logistic_regression",
  predictors = c("alcohol", "volatile_acidity", "sulphates", "total_sulfur_dioxide", "density"),
  response = "excellent"
)
```

Excellent. Now, the point of the held-back wines is that the model has never seen them. Giving them to `predictWithModel()` asks the model for a probability and a call for each one, exactly as it would for wines that have not yet been tasted:


``` r
held_back_predictions <- predictWithModel(
  data = held_back_wines,
  model = wine_model
)

held_back_predictions %>%
  select(wine, excellent, probability_yes, predicted_class) %>%
  head()
## # A tibble: 6 × 4
##    wine excellent probability_yes predicted_class
##   <int> <chr>               <dbl> <chr>          
## 1     4 no                0.0524  no             
## 2     8 yes               0.0220  no             
## 3    12 no                0.0592  no             
## 4    16 no                0.00913 no             
## 5    20 no                0.128   no             
## 6    24 no                0.0136  no
```

Good! Next, how does a probability become a call? Through a **cut-off**. `predictWithModel()` calls a wine "yes" when its `probability_yes` is 0.5 or more, and "no" otherwise. We can count how many held-back wines fall on each side:


``` r
held_back_predictions %>%
  group_by(predicted_class) %>%
  summarize(n = n())
## # A tibble: 2 × 2
##   predicted_class     n
##   <chr>           <int>
## 1 no                370
## 2 yes                29
```


``` r
ggplot(held_back_predictions, aes(x = alcohol, y = probability_yes, color = excellent)) +
  geom_point() +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-625-1.png" alt="Each held-back wine's predicted probability of being excellent, against the 0.5 cut-off. Scatter plot with alcohol content (percent by volume) on the horizontal axis and the probability that the wine is excellent, from a logistic regression model on five chemical predictors, on the vertical axis; color shows whether the tasters rated the wine excellent, and the dashed line marks the 0.5 cut-off above which the model calls a wine excellent. Each point is one held-back red wine. Data: wine_quality, red wines in the held-back set." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-625)Each held-back wine's predicted probability of being excellent, against the 0.5 cut-off. Scatter plot with alcohol content (percent by volume) on the horizontal axis and the probability that the wine is excellent, from a logistic regression model on five chemical predictors, on the vertical axis; color shows whether the tasters rated the wine excellent, and the dashed line marks the 0.5 cut-off above which the model calls a wine excellent. Each point is one held-back red wine. Data: wine_quality, red wines in the held-back set.</p>
</div>

Nothing about 0.5 is fixed. It is a natural default (call yes when yes is more likely than not), but a winery hunting for every excellent wine might rather call yes at a lower probability, and accept that some of those calls will be wrong. `predictWithModel()` has no argument for the cut-off, but we can still move the cut-off using `mutate()` on the probability column, then writing a new call from `probability_yes`:


``` r
held_back_predictions %>%
  mutate(called_at_0.3 = ifelse(probability_yes >= 0.3, "yes", "no")) %>%
  group_by(called_at_0.3) %>%
  summarize(n = n())
## # A tibble: 2 × 2
##   called_at_0.3     n
##   <chr>         <int>
## 1 no              338
## 2 yes              61
```

A lower cut-off calls more wines yes, and a higher one calls fewer wines yes. The probabilities themselves do not change: only the line drawn across them moves.

#### concept check {-}

Fill in the blank with a cut-off of 0.2, then press Run to see how many held-back wines are called excellent at that cut-off.

<div class="webr-cell"><textarea class="webr-code">wine_model <- buildModel(
  data = training_wines,
  model_type = "logistic_regression",
  predictors = c("alcohol", "volatile_acidity", "sulphates", "total_sulfur_dioxide", "density"),
  response = "excellent"
)

predictWithModel(data = held_back_wines, model = wine_model) %>%
  mutate(called_at_low_cutoff = ifelse(probability_yes >= ____, "yes", "no")) %>%
  group_by(called_at_low_cutoff) %>%
  summarize(n = n())</textarea></div>

<div class="selfcheck" data-answer="0" data-explain="Every wine with a probability of 0.5 or more also has one of 0.2 or more, so lowering the cut-off can only add yes calls, never remove them. The probabilities are unchanged; only the line that turns them into calls has moved.">
<p class="scq">Self-check: compared with the default cut-off of 0.5, what does a cut-off of 0.2 do?</p>
<label><input type="radio"> Calls at least as many wines excellent, and usually more, without changing any wine's probability</label>
<label><input type="radio"> Calls fewer wines excellent, because the model has become stricter</label>
<label><input type="radio"> Changes each wine's probability_yes, then calls them at 0.5 as before</label>
</div>

<hr>

## which predictors matter most {-}

With several predictors in the model, a natural question is which of them drives the probability most strongly. In the regression chapter we met that same question (and the associated trap and its fix, which carries over to classification unchanged. Here are the coefficients of the five-predictor model, ranked by size:


``` r
wine_model$metrics %>%
  filter(type == "coefficient", variable != "(Intercept)") %>%
  arrange(desc(abs(value)))
##               variable       value      std_err        type
## 1              density 14.92792540 55.707270516 coefficient
## 2            sulphates  3.35812659  0.576221181 coefficient
## 3     volatile_acidity -3.33114501  0.664929422 coefficient
## 4              alcohol  1.01902574  0.110519870 coefficient
## 5 total_sulfur_dioxide -0.01401004  0.004086754 coefficient
##        p_value  p_value_adj
## 1 7.887217e-01 1.000000e+00
## 2 5.614835e-09 2.807418e-08
## 3 5.449447e-07 2.179779e-06
## 4 2.962855e-20 1.777713e-19
## 5 6.076894e-04 1.823068e-03
```

These raw coefficients mostly reflect units. Density barely changes from one wine to the next, so a change of one whole gram per milliliter is far larger than any difference between two wines in the table, and its coefficient is the largest of the five for that reason alone. Total sulfur dioxide is the opposite: it is measured in milligrams per liter and spreads over a range of a hundred or more, so one unit of it is a tiny change and its coefficient is tiny. Ranking these numbers ranks the units, not the predictors.

The fix is the same as in the regression chapter: scale each predictor to a mean of zero and a standard deviation of one before fitting (scaling is introduced in the distances and scaling chapter), with `scale_variance = TRUE`. Each coefficient then describes a one-standard-deviation change in its predictor, which is comparable across predictors:


``` r
scaled_wine_model <- buildModel(
  data = training_wines,
  model_type = "logistic_regression",
  predictors = c("alcohol", "volatile_acidity", "sulphates", "total_sulfur_dioxide", "density"),
  response = "excellent",
  scale_variance = TRUE
)

scaled_wine_model$metrics %>%
  filter(type == "coefficient", variable != "(Intercept)") %>%
  arrange(desc(abs(value)))
##               variable       value    std_err        type
## 1              alcohol  1.09173405 0.11840555 coefficient
## 2     volatile_acidity -0.59369471 0.11850732 coefficient
## 3            sulphates  0.54458762 0.09344583 coefficient
## 4 total_sulfur_dioxide -0.45069272 0.13146786 coefficient
## 5              density  0.02818328 0.10517291 coefficient
##        p_value  p_value_adj
## 1 2.962855e-20 1.481428e-19
## 2 5.449447e-07 1.634834e-06
## 3 5.614835e-09 2.245934e-08
## 4 6.076894e-04 1.215379e-03
## 5 7.887217e-01 7.887217e-01
```

After scaling, the ranking no longer follows the units: each coefficient is the change in log-odds for a one-standard-deviation change in that predictor, so the predictor at the top of this list is the one that moves the probability most. Three further points:

- The ranking uses the size of each coefficient, `abs(value)`, because the sign only gives the direction. A negative coefficient, such as the one on volatile acidity, means the probability of yes falls as that predictor rises, and it can matter just as much as a positive one.
- As in linear regression, scaling changes the units of the coefficients, not the model. The scaled and unscaled models give every wine the same probability, and `predictWithModel()` scales a new table with the training wines' means and standard deviations, so the held-back wines go in as measured.
- Scaling the predictor columns by hand with `mutate(across(c(...), scale))` before `buildModel()` gives the same coefficients, provided it is done on the training rows. It is a sound way to rank predictors, but a model built that way then needs every new table scaled with the training rows' means and standard deviations before it can predict, so `scale_variance = TRUE` is the safer route when the model will also be used for predictions.

A bar chart shows the same ranking at a glance. Plot the size of each scaled coefficient, `abs(value)`, so that a strong negative predictor stands as long as an equally strong positive one:


``` r
scaled_wine_coefficients <-scaled_wine_model$metrics %>%
  filter(type == "coefficient", variable != "(Intercept)")

ggplot(scaled_wine_coefficients, aes(x = abs(value), y = reorder(variable, abs(value)))) + geom_col()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-629-1.png" alt="Scaled coefficients rank five chemical predictors by how strongly they move the probability that a red wine is excellent. Horizontal bar chart with the size of each scaled coefficient, in log-odds per one standard deviation of the predictor, on the horizontal axis and the predictor on the vertical axis; each bar is one of the five predictors in a logistic regression model of whether a red wine is excellent, and its length is the absolute value of that predictor's scaled coefficient, so a predictor that lowers the probability of excellent has a bar as long as one that raises it equally. Bars are ordered by length. Data: wine_quality, red wines in the training set." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-629)Scaled coefficients rank five chemical predictors by how strongly they move the probability that a red wine is excellent. Horizontal bar chart with the size of each scaled coefficient, in log-odds per one standard deviation of the predictor, on the horizontal axis and the predictor on the vertical axis; each bar is one of the five predictors in a logistic regression model of whether a red wine is excellent, and its length is the absolute value of that predictor's scaled coefficient, so a predictor that lowers the probability of excellent has a bar as long as one that raises it equally. Bars are ordered by length. Data: wine_quality, red wines in the training set.</p>
</div>

#### concept check {-}

Fill in the blank with the value that makes `buildModel()` scale the predictors, then press Run to rank them.

<div class="webr-cell"><textarea class="webr-code">scaled_wine_model <- buildModel(
  data = training_wines,
  model_type = "logistic_regression",
  predictors = c("alcohol", "volatile_acidity", "sulphates", "total_sulfur_dioxide", "density"),
  response = "excellent",
  scale_variance = ____
)

scaled_wine_model$metrics %>%
  filter(type == "coefficient", variable != "(Intercept)") %>%
  arrange(desc(abs(value)))</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="A coefficient is the change in the log-odds for a one-unit change in its predictor. Density varies so little between wines that one gram per milliliter is far beyond anything in the data, so its raw coefficient is huge whatever its real influence. Scaling puts every predictor on the same footing first.">
<p class="scq">Self-check: why does density have such a large coefficient in the model built on the raw, unscaled predictors?</p>
<label><input type="radio"> Density is the strongest influence on whether a wine is excellent</label>
<label><input type="radio"> Density barely varies between wines, so one unit of it is an enormous change</label>
<label><input type="radio"> Density has the most missing values of the five predictors</label>
</div>

<hr>

## judging a classifier on held-back cases {-}

A classification model is judged by its calls on the held-back data (wines, in this case). The obvious first number is **accuracy**, the share of calls that are correct:


``` r
held_back_predictions %>%
  summarize(accuracy = mean(predicted_class == excellent))
## # A tibble: 1 × 1
##   accuracy
##      <dbl>
## 1    0.897
```

`predicted_class == excellent` is `TRUE` for every wine the model called correctly, and the mean of a column of `TRUE` and `FALSE` is the share that are `TRUE`.

However, accuracy alone can mislead, and this dataset is an example of how that can happen. Consider a "model" that ignores the chemistry and calls every wine "no":


``` r
held_back_predictions %>%
  mutate(always_no = "no") %>%
  summarize(
    model_accuracy = mean(predicted_class == excellent),
    always_no_accuracy = mean(always_no == excellent)
  )
## # A tibble: 1 × 2
##   model_accuracy always_no_accuracy
##            <dbl>              <dbl>
## 1          0.897              0.885
```

Only 46 of the 399 held-back wines are excellent, so calling every wine "no" is right for the other 353: an accuracy of about 88%, from a rule that has no basis in anything to do with the wine. Whenever “yes" is rare, the always-"no" rule scores a high accuracy, and a real model's accuracy has to be read against it.

What the always-"no" rule cannot do is find excellent wine. So the second question to ask of a classifier is about the yes cases themselves. Of the held-back wines that really are excellent, how many did the model **catch** (call yes), and how many did it **miss** (call no)?


``` r
held_back_predictions %>%
  filter(excellent == "yes") %>%
  summarize(
    excellent_wines = n(),
    caught = sum(predicted_class == "yes"),
    missed = sum(predicted_class == "no")
  )
## # A tibble: 1 × 3
##   excellent_wines caught missed
##             <int>  <int>  <int>
## 1              46     17     29
```

The always-"no" rule catches none of these 46 wines and misses all of them, however high its accuracy. Two classifiers with almost the same accuracy can differ completely here, and a model that catches some of the excellent wines is almost certainly far more useful than one that catches none. The caught and missed counts are what show the difference. So an analyst should report caught and missed beside accuracy, never just accuracy alone.

Caught and missed describe only the wines that really are excellent. The ordinary wines can be called correctly or incorrectly too, and putting all four types of counts together gives the standard summary of a classifier's performance: the **confusion matrix**. It is a two-by-two table that sorts every held-back case by reality (the rows) and what the model called (the columns):

| | called no | called yes |
|---|---|---|
| **really no** | correctly called no (true negative) | false alarm (false positive) |
| **really yes** | missed (false negative) | caught (true positive) |

(The table is in the order R prints it below, "no" before "yes"; many other texts put yes first, so always check the labels rather than the position when working with confusion matrices.) The two cells on the diagonal are the right calls, and the other two are the two different kinds of mistake. A false alarm (false positive) is an ordinary wine called excellent; a miss is an excellent wine called ordinary (false negative). Counting the held-back wines by both columns at once, then spreading the calls across the columns, builds the confusion matrix:


``` r
held_back_predictions %>%
  group_by(excellent, predicted_class) %>%
  summarize(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = predicted_class, values_from = n, names_prefix = "called_")
## # A tibble: 2 × 3
##   excellent called_no called_yes
##   <chr>         <int>      <int>
## 1 no              341         12
## 2 yes              29         17
```

Accuracy is the two diagonal cells divided by all four. Two other numbers come from the matrix, and each answers a sharper question than accuracy does:

- **Recall** is caught ÷ (caught + missed): of the cases that really are yes, the share the model caught. A model with high recall rarely misses an excellent wine.
- **Precision** is caught ÷ (caught + false alarms): of the cases the model called yes, the share that really are yes. A model with high precision is usually right when it says "excellent."

The `scoreModel()` function does this counting in one step. Give it the predictions and the name of the response column, and it returns the four cells of the confusion matrix (`caught`, `missed`, `false_alarms` and `correct_no`, the cases correctly called no) along with accuracy, precision and recall:


``` r
scoreModel(held_back_predictions, response = "excellent")
## # A tibble: 1 × 8
##   cutoff caught missed false_alarms correct_no accuracy
##    <dbl>  <int>  <int>        <int>      <int>    <dbl>
## 1    0.5     17     29           12        341    0.897
## # ℹ 2 more variables: precision <dbl>, recall <dbl>
```

The always-"no" rule has a recall of zero, since it catches nothing, and no precision at all: it never calls a wine excellent, so there are no yes calls to be right about (R reports this as `NaN`, "not a number").

The cut-off from earlier in the chapter moves these numbers in opposite directions. Lowering it calls more wines excellent, which catches more of the excellent wines (recall rises) but also produces more false alarms (precision falls):

`scoreModel()` calls each case from its probability, so it can score several cut-offs at once, one row per cut-off:


``` r
scoreModel(held_back_predictions, response = "excellent", cutoff = c(0.3, 0.5, 0.7))
## # A tibble: 3 × 8
##   cutoff caught missed false_alarms correct_no accuracy
##    <dbl>  <int>  <int>        <int>      <int>    <dbl>
## 1    0.3     26     20           35        318    0.862
## 2    0.5     17     29           12        341    0.897
## 3    0.7      3     43            1        352    0.890
## # ℹ 2 more variables: precision <dbl>, recall <dbl>
```

Raising the cut-off does the opposite: fewer, surer yes calls, with higher precision and lower recall. Where to put the cut-off depends on what a miss costs compared with a false alarm. A missed excellent wine is a lost sale, but a missed disease is a missed diagnosis, so a medical screen favors recall while a winery choosing which bottles to put its premium label on likely favors precision.

#### concept check {-}

Fill in the blank with the value that keeps only the wines that really are excellent, then press Run to count how many the model caught and missed.

<div class="webr-cell"><textarea class="webr-code">wine_model <- buildModel(
  data = training_wines,
  model_type = "logistic_regression",
  predictors = c("alcohol", "volatile_acidity", "sulphates", "total_sulfur_dioxide", "density"),
  response = "excellent"
)

predictWithModel(data = held_back_wines, model = wine_model) %>%
  filter(excellent == "____") %>%
  summarize(
    excellent_wines = n(),
    caught = sum(predicted_class == "yes"),
    missed = sum(predicted_class == "no")
  )</textarea></div>

<div class="selfcheck" data-answer="2" data-explain="When yes is rare, calling everything no is right for every no case, so its accuracy is high. But it catches none of the yes cases. Accuracy has to be read beside the number caught and missed.">
<p class="scq">Self-check: a rule that calls every held-back wine "no" scores an accuracy of about 88%. What does that show?</p>
<label><input type="radio"> The rule is a good classifier for excellent wines</label>
<label><input type="radio"> Any model with an accuracy below 88% must have a mistake in its code</label>
<label><input type="radio"> When yes is rare, accuracy can be high for a rule that catches no yes cases at all, so caught and missed must be reported too</label>
</div>

<div class="selfcheck" data-answer="1" data-explain="Recall is caught ÷ (caught + missed), the share of the really excellent wines that the model calls excellent. Precision is caught ÷ (caught + false alarms), the share of the yes calls that are right. Lowering the cut-off adds yes calls, which catches more excellent wines (recall up) but adds false alarms (precision down).">
<p class="scq">Self-check: a winery wants to find as many of its excellent wines as possible, even if some ordinary wines get called excellent along the way. Which number should it watch, and which way should it move the cut-off?</p>
<label><input type="radio"> Precision, and raise the cut-off</label>
<label><input type="radio"> Recall, and lower the cut-off</label>
<label><input type="radio"> Accuracy, and leave the cut-off at 0.5</label>
</div>

<hr>

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

[]{#classification-models-summary}

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/12d_classification.pdf){.summary-pdf target="_blank"}

A yes/no response needs a classification model, not a straight line: a straight line's predictions run below 0 and above 1. **Set data aside first:** filter on the column that marks training and held-back rows, build every model on the training rows only, and keep the held-back rows (the test set) for judging. **Read the output:** `probability_yes` is the model's probability of yes, and `predicted_class` is the call at a cut-off of 0.5. Move the cut-off with a `mutate()` on the probability, knowing that a lower cut-off catches more yes cases and makes more false alarms. **Rank predictors only after scaling,** by the size of the coefficient, because raw coefficients mostly reflect units. **Judge on the held-back rows,** and never on accuracy alone: when yes is rare, calling everything "no" scores a high accuracy and catches nothing, so report how many yes cases were caught and how many were missed. `scoreModel()` gives the **confusion matrix** counts, **precision** and **recall**; a lower cut-off raises recall and lowers precision.

| Function or step | What it is for | What we set or vary |
|---|---|---|
| `filter(record == "training")` | splitting the data into training rows and held-back rows by a column, not at random | the column and its two values |
| `buildModel()` | fitting a logistic regression model to a yes/no response | `data` (training rows), `model_type = "logistic_regression"`, `predictors` (one or more), `response` |
| `predictWithModel()` | a probability and a call for every row of any table with the same predictor columns | `data` (e.g. the held-back rows), `model`; adds `probability_yes` and `predicted_class` |
| `mutate(ifelse(probability_yes >= ...))` | moving the cut-off | the cut-off value |
| `buildModel(scale_variance = TRUE)` | comparing coefficients across predictors | `TRUE` to rank predictors; rank with `arrange(desc(abs(value)))` |
| `summarize(mean(predicted_class == response))` | accuracy | compare against calling every row "no" |
| `scoreModel()` | the confusion matrix counts, accuracy, precision and recall | `data` (the predictions), `response`, `cutoff` (0.5 by default) |

<hr>

## exercises {-}


<div style="display:flex;flex-direction:column;gap:20px;margin:14px 0 8px;">
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/classification/lair/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/classification/lair/cover.png" alt="Staff Only cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/classification/lair/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Staff Only</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Classification &middot; probabilities, cut-offs, scaled predictors + caught and missed</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">It is press day at the new resort on the volcano island, and its owner tells every reporter that his eruption alarm is 99 percent accurate. Tonight there is a red glow under the blue fire and most of the staff have left the mountain. Slip away from the tour, find the records he never published, and work out what his alarm would miss.</div>
</div>
</div>
<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;">
<a href="https://thebustalab.github.io/escape_rooms/rooms/classification/observatory/play.html" style="flex:none;"><img src="https://thebustalab.github.io/escape_rooms/rooms/classification/observatory/cover.png" alt="Good Seeing cover" style="width:150px;height:150px;object-fit:cover;border-radius:10px;display:block;"></a>
<div>
<a href="https://thebustalab.github.io/escape_rooms/rooms/classification/observatory/play.html" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">Good Seeing</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Classification &middot; probabilities, cut-offs, scaled predictors + caught and missed</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">You are the last worker at the old observatory on the volcano&rsquo;s summit, and tonight the island&rsquo;s new owner is driving his investors up to decide whether it closes. Before their headlights reach the top, use the old astronomer&rsquo;s photographic plates to show what calling every galaxy a spiral would miss, then open the dome.</div>
</div>
</div>
</div>

<!-- PARKED until watch's scenario.json is `status: ready` (chapters/AGENTS.md: a card goes live only for a ready scenario, as for the ANOVA pair). To publish: move its card row into the live Staff Only cat() above (before the flex-column's closing </div>, every line at column 0) and delete this comment.
The practice world below runs both class days of this chapter and can be played on your own at any time. The two graded escape rooms for this chapter, *Staff Only* and *Good Seeing*, will be linked here when they open.


-->


<hr>

## further reading {-}

- [An Introduction to Statistical Learning](https://www.statlearning.com/). A free textbook whose classification chapter introduces logistic regression, the choice of a cut-off and the trade-off between catching yes cases and making false alarms, with worked examples in R.

- [Classification, Google Machine Learning Crash Course](https://developers.google.com/machine-learning/crash-course/classification). A short interactive module on thresholds, accuracy and its limits with imbalanced classes, and the confusion matrix, precision and recall.

- [Wine Quality dataset, UCI Machine Learning Repository](https://archive.ics.uci.edu/dataset/186/wine+quality). The source of this chapter's red wines: physicochemical measurements and tasters' scores for Portuguese vinho verde wines, with the original study that modeled the scores.

<!-- end classification models -->

________________________________________________________________________________________________
________________________________________________________________________________________________
________________________________________________________________________________________________

# (PART) MODELS


<!-- start machine learning -->

<!-- DRAFT (2026-10-20): split out of 12_numerical_models.Rmd. Holds the training/testing and random-forest
material while the chapter is written; plan in notes/modeling_split_notes.md -> Chapter C. -->

# machine learning models {#machine-learning -}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/random_forests.jpeg" alt="" width="100%" style="display: block; margin: auto;" />

Machine learning, in this chapter, uses the concept of a random forest, a collection of decision trees trained on one portion of a dataset and evaluated on a held-out portion, to predict a numerical value (regression) or a category (classification) for each sample. This analysis can be used to answer questions such as "What category does the model predict for each held-out sample, and what fraction of those predictions are correct?" or "What is the root mean squared error of the model's predictions on held-out samples?"

<hr>

The regression models in the regression chapter are simple enough to read directly: a slope, an intercept, a ranked list of coefficients. Some questions care less about reading the model than about getting the prediction right. Does this patient's blood chemistry point to kidney disease? What Valine abundance should we expect, given thirty other metabolites at once? Questions like these, which sort samples into classes or predict a value from many measurements, come up wherever a chemical profile is used to diagnose, classify or forecast. This chapter turns to flexible models that are judged mainly by how well they predict, starting with random forests, which can predict either a number (regression) or a category (classification). Because a flexible model can fit the noise in its own data, the chapter also covers why a model is judged on data it has not seen.

*This chapter is a draft. It currently holds the random-forest material that used to sit in the numerical models chapter, and will grow into a full chapter on training, testing and comparing flexible models against simple ones.*

## why hold data back {-}

Increasingly complex predictive models do not always have higher accuracy. If a model is too complex we say that the model is 'overfitted', which means that the model is capturing noise and random fluctuations in the training data and using those erroneous patterns in its predictions. On the other hand, if a model is not complex enough then it will not be able to capture important true patterns in the data that are required to make accurate predictions. This means that we have to build models with the right level of complexity.

To build a model with the appropriate level of complexity we usually use this process: (i) separate out 80% of our data and call it the training data, (ii) build a series of models with varying complexity using the training data, (iii) use each of the models to make predictions about the remaining 20% of the data (the testing data), (iv) whichever model has the best predictive accuracy on the remaining 20% is the model with the appropriate level of complexity.

The examples below use `metabolomics_data` with its missing values filled in by the median of each column, as in the regression chapter:


``` r
metabolomics_data[] <- lapply(metabolomics_data, function(x) Hmisc::impute(x, median(x, na.rm = TRUE)))
```

## random forests {-}

Random forests are collections of decision trees that can be used for predicting categorical variables (i.e. a 'classification' task) and for predicting numerical variables (a 'regression' task). Random forests are built by constructing multiple decision trees, each using a randomly selected subset of the training data, to ensure diversity among the trees. At each node of each tree, a number of predictors are randomly chosen as candidates for splitting the data, introducing further randomness beyond the data sampling. Among the variables randomly selected as candidates for splitting at each node, one is chosen for that node based on a criterion, such as maximizing the purity of the groups a split makes (for classification), or minimizing mean squared error (for regression), guiding the construction of a reliable ensemble model. The forest's final prediction is derived either through averaging the trees' predictions (for regression) or a majority vote (for classification).

We can use the `buildModel()` function to make a random forest model. We need to specify data, a model type, the `predictors` and the `response`, and in the case of a random forest model, we also need to provide a list of tuning parameters: `n_vars_tried_at_split`, `n_trees`, and `min_leaf_size`. Here is more information on those parameters:

- `n_vars_tried_at_split` (often called "mtry" in other packages): this parameter specifies the number of predictors that are randomly sampled as candidates at each split point in the construction of a tree. The main idea behind selecting a subset of the predictors is to introduce randomness into the model, which helps in making the model more reliable and less likely to overfit to the training data. By trying out different numbers of predictors, the model can find the right level of complexity, leading to more generalized predictions. A smaller value of `n_vars_tried_at_split` increases the randomness of the forest, potentially increasing bias but decreasing variance. Conversely, a larger value makes the model resemble a bagged ensemble of decision trees, potentially reducing bias but increasing variance.

- `n_trees` (often referred to as "num.trees" or "n_estimators" in other packages): this parameter defines the number of trees that will be grown in the random forest. Each individual tree predicts the response from the predictors it considers, and the final prediction is typically the mode (for classification tasks) or average (for regression tasks) of all individual tree predictions. Increasing the number of trees generally improves the model's performance because it averages more predictions, which tends to reduce overfitting and makes the model more stable. However, beyond a certain point, adding more trees offers diminishing returns in terms of performance improvement and can significantly increase computational cost and memory usage without substantial gains.

- `min_leaf_size` (often referred to as "min_n" in other packages): this parameter sets the minimum number of samples that must be present in a node for it to be split further. Increasing this value makes each tree in the random forest less complex by reducing the depth of the trees, leading to larger, more generalized leaf nodes. This can help prevent overfitting by ensuring that the trees do not grow too deep or too specific to the training data. Careful tuning of this parameter strikes a balance between the model's ability to capture the underlying patterns in the data and its generalization to unseen data.

`buildModel()` explores a number of settings for these parameters, then selects the combination with the highest predictive accuracy. In this function:

- `data` specifies the dataset to be used for model training, here `metabolomics_data`.
- `model_type` defines the type of model to build, with "random_forest_regression" indicating a random forest model for regression tasks.
- `predictors` selects the predictors for the model, here columns 3 to 32 of `metabolomics_data`.
- `response` is the variable the model predicts, in this case, "Valine".

The `optimization_parameters` argument takes a list to define the grid of parameter values to try: `n_vars_tried_at_split`, `n_trees`, and `min_leaf_size`. The `seq()` function generates sequences of numbers and is used here to create ranges for each parameter:

- `n_vars_tried_at_split = seq(1,20,5)` generates a sequence for the number of variables tried at each split, starting at 1 and going up in steps of 5 without passing 20 (1, 6, 11, 16).
- `n_trees = seq(1,40,10)` creates a sequence for the number of trees in the forest, starting at 1 and going up in steps of 10 without passing 40 (1, 11, 21, 31).
- `min_leaf_size = seq(1,3,1)` defines the minimal size of leaf nodes, ranging from 1 to 3 in steps of 1.

This setup creates a grid of parameter combinations where each combination of `n_vars_tried_at_split`, `n_trees`, and `min_leaf_size` defines a unique random forest model. The function tests each combination within this grid to identify the model that performs best according to a given evaluation criterion, effectively searching through a defined parameter space to optimize the random forest's performance. This approach allows for a systematic exploration of how different configurations affect the model's ability to predict the response, enabling the selection of the most effective model configuration based on the dataset and task at hand.


``` r
random_forest_model <- buildModel(
    data = metabolomics_data,
    model_type = "random_forest_regression",
    predictors = colnames(metabolomics_data)[3:32],
    response = "Valine",
    optimization_parameters = list(
      n_vars_tried_at_split = seq(1,20,5),
      n_trees = seq(1,40,10),
      min_leaf_size = seq(1,3,1)
    )
)

names(random_forest_model)
## [1] "model_type" "response"   "predictors" "metrics"   
## [5] "model"
```

The above code builds our random forest model. Its output provides both the model itself and key components indicating the performance and configuration of the model. Here's a breakdown of each part of the output:

`$model_type` tells us what type of model this is, `$response` names the response the model predicts, and `$predictors` lists the predictors it was built from.

`$model` shows the configuration of the best random forest model that was created.

`$metrics` provides detailed results of model performance across the different combinations of the random forest parameters. For each combination, it shows:

- `n_vars_tried_at_split`, `n_trees` and `min_leaf_size`: the specific values used in that model configuration.
- `.metric`: the performance metric used. For a regression forest this is RMSE, the root mean squared error of the predictions; for a classification forest it is accuracy, how often the model predicts the correct class.
- `.estimator`: the type of calculation behind the metric ("standard" for RMSE; "binary" when a classifier chooses between two classes).
- `mean`: the average of the metric across the cross-validation folds.
- `fold_cross_validation`: the number of folds used in cross-validation.
- `std_err`: the standard error of the mean, providing an idea of the variability in model performance.
- `.config`: a unique identifier for each model configuration tested.

We can thus inspect the performance of the model based on the specific parameters used during configuration. This can help us understand if we are exploring the right parameter space. In this case we are doing regression, and the performance metric reported is RMSE: root mean squared error. Smaller values indicate a better model.


``` r
library(viridis)
random_forest_model$metrics %>%
    ggplot(aes(x = n_vars_tried_at_split, y = n_trees, fill = mean)) +
    facet_grid(.~min_leaf_size) +
    scale_fill_viridis(direction = -1) +
    geom_tile() +
    theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-670-1.png" alt="Prediction error of random forest models for valine across the parameter grid. Tile plots, one panel per minimum leaf size; the horizontal axis is the number of variables tried at each split, the vertical axis is the number of trees, and tile color is the mean root mean squared error across cross-validation folds, with lighter tiles marking lower error. Each tile is one parameter combination. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-670)Prediction error of random forest models for valine across the parameter grid. Tile plots, one panel per minimum leaf size; the horizontal axis is the number of variables tried at each split, the vertical axis is the number of trees, and tile color is the mean root mean squared error across cross-validation folds, with lighter tiles marking lower error. Each tile is one parameter combination. Data: metabolomics_data.</p>
</div>

We can use the model to make predictions with the `predictWithModel()` function:


``` r
random_forest_predictions <- predictWithModel(
  data = metabolomics_data,
  model = random_forest_model
)

ggplot(random_forest_predictions) +
  geom_point(
    aes(x = `iso-Leucine`, y = Valine), fill = "gold", shape = 21, color = "black"
  ) +
  geom_line(aes(x = `iso-Leucine`, y = mean(Valine)), color = "grey") +
  geom_line(aes(x = `iso-Leucine`, y = predicted_Valine), color = "maroon", size = 1) +
  theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-671-1.png" alt="Valine abundance predicted by the best random forest model. Scatter plot of measured valine against iso-leucine abundance (gold points), with the mean valine abundance as a grey line and the random forest's predictions as a maroon line. Each point is one patient. Data: metabolomics_data." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-671)Valine abundance predicted by the best random forest model. Scatter plot of measured valine against iso-leucine abundance (gold points), with the mean valine abundance as a grey line and the random forest's predictions as a maroon line. Each point is one patient. Data: metabolomics_data.</p>
</div>

In addition to regression modeling, random forests can also be used to do classification modeling. In classification modeling, we are trying to predict a categorical response from a set of predictors. For example, we might want to predict whether a patient has a disease or not based on their metabolomics data. All we have to do is set the `model_type` to "random_forest_classification" instead of "random_forest_regression". Let's try that now:


``` r
set.seed(123)
unknown <- metabolomics_data[35:40,]

rfc <- buildModel(
  data = metabolomics_data[c(1:34, 41:93),],
  model_type = "random_forest_classification",
  predictors = colnames(metabolomics_data)[3:75],
  response = "patient_status",
  optimization_parameters = list(
    n_vars_tried_at_split = seq(5,50,5),
    n_trees = seq(10,100,10),
    min_leaf_size = seq(1,3,1)
  )
)
rfc$metrics %>% arrange(desc(mean))
## # A tibble: 300 × 9
##    n_vars_tried_at_split n_trees min_leaf_size .metric 
##                    <dbl>   <dbl>         <dbl> <chr>   
##  1                    20      70             3 accuracy
##  2                     5      30             1 accuracy
##  3                    20      50             3 accuracy
##  4                    20      10             2 accuracy
##  5                    10      90             3 accuracy
##  6                    15      10             3 accuracy
##  7                    30      10             1 accuracy
##  8                     5      20             3 accuracy
##  9                     5      50             1 accuracy
## 10                    20      40             2 accuracy
## # ℹ 290 more rows
## # ℹ 5 more variables: .estimator <chr>, mean <dbl>,
## #   std_err <dbl>, .config <chr>,
## #   fold_cross_validation <int>
```

Our best settings lead to a model with >90% accuracy. Again we can look at how accuracy varies across the parameter grid:


``` r
rfc$metrics %>%
    ggplot(aes(x = n_vars_tried_at_split, y = n_trees, fill = mean)) +
    facet_grid(.~min_leaf_size) +
    scale_fill_viridis(direction = -1) +
    geom_tile() +
    theme_bw()
```

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-673-1.png" alt="Accuracy of random forest classifiers for patient status across the parameter grid. Tile plots, one panel per minimum leaf size; the horizontal axis is the number of variables tried at each split, the vertical axis is the number of trees, and tile color is the mean accuracy across cross-validation folds. Each tile is one parameter combination. Data: metabolomics_data, with six patients held out." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-673)Accuracy of random forest classifiers for patient status across the parameter grid. Tile plots, one panel per minimum leaf size; the horizontal axis is the number of variables tried at each split, the vertical axis is the number of trees, and tile color is the mean accuracy across cross-validation folds. Each tile is one parameter combination. Data: metabolomics_data, with six patients held out.</p>
</div>

We can also make predictions on data the model has not seen, here the six patients that were held out. For a classification model, `predictWithModel()` adds one `probability_` column per category and a `predicted_class` column holding the most probable one, so we can set the predictions beside the real status:


``` r
predictions <- predictWithModel(
  data = unknown,
  model = rfc
)

predictions %>%
  select(patient_status, predicted_class, starts_with("probability_"))
## # A tibble: 6 × 4
##   patient_status predicted_class probability_healthy
##   <chr>          <chr>                         <dbl>
## 1 healthy        healthy                      0.829 
## 2 healthy        healthy                      0.9   
## 3 healthy        healthy                      0.793 
## 4 kidney_disease kidney_disease               0.0190
## 5 kidney_disease kidney_disease               0.0357
## 6 kidney_disease kidney_disease               0.0429
## # ℹ 1 more variable: probability_kidney_disease <dbl>
```

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/12c_machine_learning.pdf){.summary-pdf target="_blank"}

Flexible models are judged by how well they predict data they have not seen, because a model that is too complex fits the noise in its training data. A **random forest** builds many decision trees, each from a random subset of the data and trying a random subset of the predictors at each split, then averages their predictions (regression) or takes a majority vote (classification). The kind of response decides the `model_type`. `buildModel()` tries every combination of settings in the `optimization_parameters` grid and reports each one's cross-validated metric: RMSE for regression, where lower is better, and accuracy for classification, where higher is better. `predictWithModel()` then applies the best model to new samples.

| Function or setting | What it is for | What we set or vary |
|---|---|---|
| `model_type = "random_forest_regression"` | a forest that predicts a number, such as Valine abundance | used with a numeric `response` |
| `model_type = "random_forest_classification"` | a forest that predicts a category, such as `patient_status` | used with a categorical `response` |
| `buildModel()` | building and tuning the forest | `data`, `model_type`, `predictors`, `response`, `optimization_parameters` |
| `optimization_parameters` | the grid of settings to try, as a `list()` of `seq()` ranges | the three settings below |
| `n_vars_tried_at_split` | how many predictors are candidates at each split | smaller values make the forest more random |
| `n_trees` | how many trees the forest grows | more trees give steadier predictions, with diminishing returns |
| `min_leaf_size` | the fewest samples a node needs before it is split again | larger values make simpler, less overfitted trees |
| `$metrics` | one row per combination, with `mean` holding its cross-validated `.metric` | for a classifier, sort with `arrange(desc(mean))` (higher accuracy is better), or map it across the grid with `geom_tile()` |
| `predictWithModel()` | predictions for samples the model was not built on, returned as the same table with `predicted_<response>` (regression) or `probability_` and `predicted_class` columns (classification) added | `data`, and `model` (the whole `buildModel()` output) |

<!-- ## exercises {-}

-->

<hr>

## further reading {-}

- [StatQuest: Random Forests Part 1 - Building, Using and Evaluating](https://www.youtube.com/watch?v=J4Wdy0Wc_xQ). Josh Starmer's short video builds a random forest from bootstrapped decision trees, then shows how the out-of-bag samples measure its accuracy. A good first pass on what a random forest is before running `buildModel()`.

- [Common machine learning tasks](https://pythonprogramminglanguage.com/machine-learning-tasks/). An overview of core machine learning paradigms (classification, regression, and clustering) with brief definitions and examples to help orient the reader among ML methods.

- [Tidymodels: tidy machine learning in R](http://www.rebeccabarter.com/blog/2020-03-25_machine_learning/). Rebecca Barter's comprehensive walkthrough of the tidymodels ecosystem, covering data preprocessing, model specification, cross-validation, and hyperparameter tuning in a unified tidyverse-friendly workflow.

- [Tutorial on tidymodels for Machine Learning](https://hansjoerg.me/2020/02/09/tidymodels-for-machine-learning/). Demonstrates how to use tidymodels as a modular alternative to caret, walking through a complete machine learning project with preprocessing, model building, and hyperparameter tuning.

- [Dials, Tune, and Parsnip: Tidymodels' Way to Create and Tune Model Parameters](https://towardsdatascience.com/dials-tune-and-parsnip-tidymodels-way-to-create-and-tune-model-parameters-c97ba31d6173). Explores three tidymodels packages for managing and tuning hyperparameters, explaining how dials, tune, and parsnip work together in a machine learning workflow.

<!-- end machine learning -->


# language models {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/embedding.jpeg" alt="" width="100%" style="display: block; margin: auto;" />

Language models use the concept of an embedding, a numerical vector computed from a piece of text by a model trained on large collections of text, to convert the text in a dataset into vectors that can be compared with cosine distance and examined with PCA, and generative models use the same approach to produce new text from a prompt. This analysis can be used to answer questions such as "Which publication titles in this set have the most similar embeddings?", "Do these odor descriptions separate along the first principal components of their embeddings?", or "What tags does the generative model assign to each abstract?"

<hr>

Much of the information in science is written rather than measured: paper titles and abstracts, odor descriptions, notes on samples. Earlier chapters analyzed numerical data, and language models are how text joins those analyses. Language models are algorithms trained on large amounts of text, and in this chapter we focus on embedding models, which convert each piece of text into an **embedding**: a vector of numbers that captures its essential features, so that texts with similar meanings end up with similar vectors. Once text is in that form, the techniques we have already covered apply to it directly. Here we use PCA to see which publication titles from a PubMed search, or which odor descriptions, group together, and because embeddings are compared by direction rather than size, cosine distance (from the distances and scaling chapter) is the usual way to measure how alike two of them are. The chapter closes with generative models, which build on the same machinery to write new text, such as tags summarizing each abstract. The next chapter applies the embedding idea to protein sequences.

To run the analyses in this chapter, you will need three things.

1. Please ensure that your computer can load the tidyverse and phylochemistry (see "installation" in the appendix). Some functions in this chapter may prompt you to install additional R packages the first time you use them.

``` r
library(tidyverse)
library(phylochemistry)
```
2. Please create an account and obtain an API key at https://pubmed.ncbi.nlm.nih.gov/ (Login > Account Settings > API Key Management), then store it as described just below.
3. Please set up your class tokens for the course language model endpoints, following the *setting up your class tokens* section below.

Your PubMed API key and your class tokens are long sequences of numbers and letters, like passwords. Keep them handy, and keep them private.

A basic form of an embedding model is a neural network called an autoencoder. Autoencoders consist of two main parts: an encoder and a decoder. The encoder takes the input data and compresses it into a lower-dimensional representation, called an embedding. The decoder then reconstructs the original input from this embedding, and the output from the decoder is compared against the original input. The model (the encoder and the decoder) is then iteratively optimized with the objective of minimizing a loss function that measures the difference between the original input and its reconstruction, resulting in an embedding model that creates meaningful embeddings that capture the important aspects of the original input.

## setting up your class tokens {-}

The embedding and text generation models used in this chapter are served by the course's own endpoints, so you do **not** need a Hugging Face account or any commercial API key of your own. What you do need is a token for each endpoint. **Both tokens are posted on the course Canvas page.** Treat them exactly like passwords: do not type them into your scripts, do not share them outside the class, and never commit them to GitHub. Your own PubMed key from step 2 above gets stored in the same place, and deserves the same care.

Rather than putting any of these in your code, you will store them in a file that R reads automatically when it starts up, called `.Renviron`, which lives in your home directory. Open it by running:


``` r
file.edit("~/.Renviron")
```

That will open an editor (the file may well be empty, or may not exist yet, and that is fine). Add the following five lines, replacing each `paste_..._here` with the matching value (the two class tokens from Canvas, and your own PubMed key), then save the file:

```
EMBED_SERVER_URL=https://embed.lbusta.org
EMBED_SERVER_TOKEN=paste_the_embedding_token_here
GENERATE_SERVER_URL=https://generate.lbusta.org
GENERATE_SERVER_TOKEN=paste_the_generation_token_here
PUBMED_TOKEN=paste_your_own_pubmed_key_here
```

Now **restart R**, because `.Renviron` is only read when R starts (in RStudio: Session > Restart R). Once R has restarted, check that it can see your settings:


``` r
Sys.getenv("EMBED_SERVER_URL")
```

If that prints the address of the embedding endpoint, you are ready to go. If it prints an empty string `""`, then R is not seeing the file. Make sure you saved `.Renviron`, that it is in your home directory, and that you restarted R afterwards.

With those variables set, `embedText()` and `generateText()` will send their requests to the course endpoints automatically, and `searchPubMed()` will pick up your key with `Sys.getenv("PUBMED_TOKEN")`. You will notice that no actual key or token appears anywhere in the code in this chapter, which is exactly the point: secrets belong in your environment, not in your analysis scripts.

## pre-reading {-}

Please read over the following:

- [Text Embeddings: Comprehensive Guide](https://towardsdatascience.com/text-embeddings-comprehensive-guide-afd97fce8fb5). In her article, "Text Embeddings: Comprehensive Guide", Mariya Mansurova explores the evolution, applications, and visualization of text embeddings. Beginning with early methods like Bag of Words and TF-IDF, she traces how embeddings have advanced to capture semantic meaning, highlighting significant milestones such as word2vec and transformer-based models like BERT and Sentence-BERT. Mansurova explains how these embeddings transform text into vectors that computers can analyze for tasks like clustering, classification, and anomaly detection. She provides practical examples using tools like OpenAI's embedding models and dimensionality reduction techniques, making this article an in-depth resource for both theoretical and hands-on understanding of text embeddings.

## text embeddings {-}

Here, we will create text embeddings using publication data from PubMed. Text embeddings are numerical representations of text that preserve important information and allow us to apply mathematical and statistical analyses to textual data. Below, we use a series of functions to obtain titles and abstracts from PubMed, create embeddings for their titles, and analyze them using principal component analysis.

First, we use the searchPubMed function to extract relevant publications from PubMed based on specific search terms. This function interacts with the PubMed website via a tool called an API. An API, or Application Programming Interface, is a set of rules that allows different software programs to communicate with each other. In this case, the API allows our code to access data from the PubMed database directly, without needing to manually search through the website.  An API key is a unique identifier that authenticates a user when using an API. It acts like a password, granting permission to access the API services. Obtaining one requires signing up for an NCBI account at https://pubmed.ncbi.nlm.nih.gov/. Here, rather than typing the key into the code, we read it out of the environment with `Sys.getenv("PUBMED_TOKEN")`, using the same `.Renviron` file set up at the start of this chapter. Pass it to the searchPubMed function along with the search terms. Here we use "beta-amyrin synthase," "friedelin synthase," "Sorghum bicolor," and "cuticular wax biosynthesis." We also specify that the results should be sorted according to relevance (as opposed to sorting by date) and that only three results per term (the top three most relevant hits) should be returned:


``` r
search_results <- searchPubMed(
  search_terms = c("beta-amyrin synthase", "friedelin synthase", "sorghum bicolor", "cuticular wax biosynthesis"),
  pubmed_api_key = Sys.getenv("PUBMED_TOKEN"),
  retmax_per_term = 3,
  sort = "relevance"
)
colnames(search_results)
## [1] "entry_number" "term"         "date"        
## [4] "journal"      "title"        "doi"         
## [7] "abstract"
select(search_results, term, title)
## # A tibble: 12 × 2
##    term                       title                         
##    <chr>                      <chr>                         
##  1 beta-amyrin synthase       Ginsenosides in Panax genus a…
##  2 beta-amyrin synthase       β-Amyrin synthase from Conyza…
##  3 beta-amyrin synthase       [Cloning and bioinformatics a…
##  4 friedelin synthase         Friedelin in plants: metaboli…
##  5 friedelin synthase         Friedelin in Maytenus ilicifo…
##  6 friedelin synthase         Friedelin Synthase from Mayte…
##  7 sorghum bicolor            Current status and prospects …
##  8 sorghum bicolor            Sorghum (Sorghum bicolor).    
##  9 sorghum bicolor            Potential food applications o…
## 10 cuticular wax biosynthesis Regulatory mechanisms underly…
## 11 cuticular wax biosynthesis Cuticular wax in wheat: biosy…
## 12 cuticular wax biosynthesis Update on Cuticular Wax Biosy…
```

The output here shows that we've retrieved records for various publications, each containing information such as the title, journal, and search term used. This gives us a dataset that we can further analyze to gain insights into the relationships between different research topics.

### GloVe embeddings {-}

GloVe (Global Vectors) embeddings represent words as fixed numeric vectors based on how often words co-occur across a large text corpus. In practice, GloVe learns a vector for each word so that words that appear in similar contexts end up with similar vectors. This means each word has a single embedding that does not change across sentences.

At the word level, each token is replaced by its corresponding vector from the GloVe table. At the sentence level, these word vectors are combined into a single vector that represents the whole sentence. A simple approach is to average the word vectors across the sentence (other approaches include weighted averages or more complex pooling).

Below, we generate sentence-level GloVe embeddings for the PubMed titles retrieved in this chapter. This uses the same PubMed results as the analysis below, but switches the embedding method to GloVe by providing a local GloVe file path. Download a GloVe file from https://nlp.stanford.edu/projects/glove/, then record where you put it in your `.Renviron` file as `GLOVE_FILE`, alongside the tokens you stored at the start of this chapter. The code below reads that setting with `Sys.getenv()`, so the file itself can live anywhere on your machine.


``` r
library(ggforce)
search_results_glove <- embedText(
  search_results,
  column_name = "title",
  path_to_glove_file = Sys.getenv("GLOVE_FILE")
)
##   |                                                          |                                                  |   0%  |                                                          |====                                              |   8%  |                                                          |========                                          |  17%  |                                                          |============                                      |  25%  |                                                          |=================                                 |  33%  |                                                          |=====================                             |  42%  |                                                          |=========================                         |  50%  |                                                          |=============================                     |  58%  |                                                          |=================================                 |  67%  |                                                          |======================================            |  75%  |                                                          |==========================================        |  83%  |                                                          |==============================================    |  92%  |                                                          |==================================================| 100%

runMatrixAnalysis(
  data = search_results_glove,
  analysis = "pca",
  columns_w_values_for_single_analyte = colnames(search_results_glove)[grep("embed", colnames(search_results_glove))],
  columns_w_sample_ID_info = c("title", "term")
) %>%
  ggplot() +
    geom_point(aes(x = Dim_1, y = Dim_2, fill = term), shape = 21, color = "black", size = 5) +
    geom_mark_ellipse(aes(x = Dim_1, y = Dim_2, fill = term), color = "black") +
    theme_minimal() +
    scale_fill_manual(values = c("maroon", "gold", "steelblue", "darkgreen"))
```

<img src="index_files/figure-html/unnamed-chunk-690-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### transformer embeddings {-}

Transformer embeddings start with a vector for each word, then update those vectors by looking at how each word relates to the other words in the sentence. In very simple terms, the model lets each word "pay attention" to the others and adjusts its vector based on that context. This creates contextual embeddings, where the same word can end up with different vectors depending on the sentence it appears in.

Below, we generate transformer-based embeddings using the course embedding endpoint. This example uses the existing PubMed results and embeds the titles with a pretrained transformer model.

Next, we use the embedText function to create embeddings for the titles of the extracted publications. Unlike PubMed, this does not need a personal API key: the request is authenticated with the class token placed in the `.Renviron` file above, and `embedText()` picks that up on its own.

To set up the embedText function, provide the dataset containing the text to be embedded (in this case, search_results, the output from the PubMed search above) and the column with the text (title). That is all it needs. The embeddings are generated using a pre-trained embedding language model called 'BAAI/bge-small-en-v1.5', which runs on the course server. This model is designed to create compact, informative numerical representations of text, making it suitable for a wide range of downstream tasks, such as clustering or similarity analysis. For more about the model and its capabilities, its documentation is at https://huggingface.co/BAAI/bge-small-en-v1.5.


``` r
search_results_embedded <- embedText(
  df = search_results,
  column_name = "title"
)
##   |                                                          |                                                  |   0%  |                                                          |==================================================| 100%
search_results_embedded[1:3,1:10]
## # A tibble: 3 × 10
##   entry_number term  date       journal title doi   abstract
##          <dbl> <chr> <date>     <chr>   <chr> <chr> <chr>   
## 1            1 beta… 2024-04-03 Acta p… Gins… 10.1… Ginseno…
## 2            2 beta… 2019-11-20 FEBS o… β-Am… 10.1… Conyza …
## 3            3 beta… 2026-11-09 Zhongg… [Clo… 10.1… Dipsaci…
## # ℹ 3 more variables: embedding_1 <dbl>, embedding_2 <dbl>,
## #   embedding_3 <dbl>
```

The output of the embedText function is a data frame where the 384 appended columns represent the embedding variables. These embeddings capture the features of each publication title. These embeddings are like bar codes:


``` r
search_results_embedded %>%
  pivot_longer(
    cols = grep("embed",colnames(search_results_embedded)),
    names_to = "embedding_variable",
    values_to = "value"
  ) %>%
  ggplot() +
    geom_tile(aes(x = embedding_variable, y = factor(entry_number), fill = value)) +
    scale_y_discrete(name = "article") +
    scale_fill_gradient(low = "white", high = "black") +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
```

<img src="index_files/figure-html/unnamed-chunk-692-1.png" alt="" width="100%" style="display: block; margin: auto;" />

To examine the relationships between the publication titles, we perform PCA on the text embeddings. We use the runMatrixAnalysis function, specifying PCA as the analysis type and indicating which columns contain the embedding values. We visualize the results using a scatter plot, with each point representing a publication title, colored by the search term it corresponds to. The `grep` function is used here to search for all column names in the `search_results` data frame that contain the word 'embed'. This identifies and selects the columns that hold the embedding values, which will be used as the columns with values for single analytes for the PCA and enable the visualization below. While we've seen lots of PCA plots over the course of our explorations, note that this one is different in that it represents the relationships between the meaning of text passages (!) as opposed to relationships between samples for which we have made many measurements of numerical attributes.


``` r
library(ggrepel)
runMatrixAnalysis(
  data = search_results_embedded,
  analysis = "pca",
  columns_w_values_for_single_analyte = colnames(search_results_embedded)[grep("embed", colnames(search_results_embedded))],
  columns_w_sample_ID_info = c("title", "journal", "term")
) %>%
  ggplot() +
    geom_label_repel(
      aes(x = Dim_1, y = Dim_2, label = str_wrap(title, width = 35)),
      size = 2, min.segment.length = 0.5, force = 50
    ) +
    geom_point(aes(x = Dim_1, y = Dim_2, fill = term), shape = 21, size = 5, alpha = 0.7) +
    scale_fill_brewer(palette = "Set1") +
    scale_x_continuous(expand = c(0,1)) +
    scale_y_continuous(expand = c(0,5)) +
    theme_minimal()
```

<img src="index_files/figure-html/unnamed-chunk-693-1.png" alt="" width="100%" style="display: block; margin: auto;" />

We can also use embeddings to examine data that are not full sentences but rather just lists of terms, such as the descriptions of odors in the `beer_components` dataset:


``` r
n <- 31

odor <- data.frame(
  sample = seq(1,n,1),
  odor = dropNA(unique(beer_components$analyte_odor))[sample(1:96, n)]
)

out <- embedText(
  odor, column_name = "odor"
)
##   |                                                          |                                                  |   0%  |                                                          |=========================                         |  50%  |                                                          |==================================================| 100%

runMatrixAnalysis(
  data = out,
  analysis = "pca",
  columns_w_values_for_single_analyte = colnames(out)[grep("embed", colnames(out))],
  columns_w_sample_ID_info = c("sample", "odor")
) -> pca_out

pca_out$color <- rgb(
  scales::rescale(pca_out$Dim_1, to = c(0, 1)),
  0,
  scales::rescale(pca_out$Dim_2, to = c(0, 1))
)

ggplot(pca_out) +
  geom_label_repel(
    aes(x = Dim_1, y = Dim_2, label = str_wrap(odor, width = 35)),
    size = 2, min.segment.length = 0.5, force = 25
  ) +
  geom_point(aes(x = Dim_1, y = Dim_2), fill = pca_out$color, shape = 21, size = 3, alpha = 0.7) +
  theme_minimal()
```

<img src="index_files/figure-html/unnamed-chunk-694-1.png" alt="" width="100%" style="display: block; margin: auto;" />

## generative models {-}

Embedding models convert language into numbers so that we can measure similarity. An extension of that same process can be used to create a generative language model, which uses embedding under the hood to generate new text when given instructions. The `generateText()` function from phylochemistry sends text to the course generation endpoint and returns a new column of model responses alongside the input data. It takes a column with prompts (the `prompt_column`, which contains the text to be processed) and, optionally, a column with system messages that steer the model's behavior (`system_column`, the instructions the model should follow when processing the input text). Each row is sent as a chat conversation: the system message sets the role, the prompt becomes the user message, and the model returns a reply.

In the example below, we ask the model to summarize each abstract with three comma-separated tags. We first add a system message to each row that defines the model's role. We then call `generateText()`, passing the abstract column as the prompt. As with `embedText()`, there is no key in the code. The class token from the `.Renviron` file authenticates the request. Finally, we select the title and the generated tags to see the results.

Note that generation is much slower and much more expensive than embedding: each row is a separate request to a large model. Keep the number of rows small while experimenting.

<!-- NOTE (2026-09-08): re-enabled after the course generation endpoint
     (generate.lbusta.org) went live; `cache = TRUE` so a rebuild does not re-spend
     the class budget on every render. It replaces the eval=FALSE stopgap from
     2026-07-21, when Hugging Face generation was dead (HTTP 402) and there was no
     student-reachable backend. See root todo.md "book LLM API calls break the render". -->

``` r
search_results$system <- paste(
  "You are a scientific literature classification expert.",
  "Your job is to generate three comma-separated tags for abstracts that you are given."
)

search_results <- generateText(
  df = search_results,
  prompt_column = "abstract",
  system_column = "system"
)

select(search_results, title, generation)
## # A tibble: 12 × 2
##    title                                          generation
##    <chr>                                          <chr>     
##  1 Ginsenosides in Panax genus and their biosynt… Ginsenosi…
##  2 β-Amyrin synthase from Conyza blinii expresse… Oxidosqua…
##  3 [Cloning and bioinformatics analysis of β-amy… Dipsacus …
##  4 Friedelin in plants: metabolism, synthase eng… Friedelin…
##  5 Friedelin in Maytenus ilicifolia Is Produced … Triterpen…
##  6 Friedelin Synthase from Maytenus ilicifolia: … Friedelin…
##  7 Current status and prospects of herbicide-res… Herbicide…
##  8 Sorghum (Sorghum bicolor).                     Sorghum t…
##  9 Potential food applications of sorghum (Sorgh… Sorghum, …
## 10 Regulatory mechanisms underlying cuticular wa… Plant cut…
## 11 Cuticular wax in wheat: biosynthesis, genetic… Plant cut…
## 12 Update on Cuticular Wax Biosynthesis and Its … plant cut…
```

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/13_language_models.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/13_language_models_flowchart.png" alt="Choosing a language model approach. This decision flowchart starts from what is wanted back from a column of text and ends at the function, and the argument that sets it up, used in this chapter. Yellow boxes are questions about the task and green boxes are the recommended function calls." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-696)Choosing a language model approach. This decision flowchart starts from what is wanted back from a column of text and ends at the function, and the argument that sets it up, used in this chapter. Yellow boxes are questions about the task and green boxes are the recommended function calls.</p>
</div>

Language models turn text into numbers. An embedding model converts each title, abstract or description into a vector (384 numbers for the course transformer model), and texts with similar meanings get similar vectors, so familiar tools such as PCA can show which ones group together. The two embedding methods differ in how they treat context: GloVe gives every word one fixed vector and averages the word vectors over a sentence, whereas a transformer adjusts each word's vector to fit the sentence around it. A generative model builds on the same machinery to write new text in response to a prompt and a system message, and it is much slower and more expensive than embedding because each row is a separate request to a large model. Keys and tokens live in `.Renviron` and are read with `Sys.getenv()`, never typed into code.

:::

| Function | What it is for | Arguments varied in this chapter |
|---|---|---|
| `searchPubMed()` | retrieve PubMed records (title, abstract, journal) for a set of search terms | `search_terms`, `pubmed_api_key = Sys.getenv("PUBMED_TOKEN")`, `retmax_per_term`, `sort` (`"relevance"` or `"date"`) |
| `embedText()`, transformer | contextual embeddings from the course endpoint (BAAI/bge-small-en-v1.5, 384 columns) | `df`, `column_name` (the class token is picked up from `.Renviron`) |
| `embedText()`, GloVe | one fixed vector per word, averaged over each sentence | `column_name`, `path_to_glove_file = Sys.getenv("GLOVE_FILE")` |
| `runMatrixAnalysis()` | PCA on the embedding columns to see which texts group together | `analysis = "pca"`, `columns_w_values_for_single_analyte` (the columns found by `grep("embed", ...)`), `columns_w_sample_ID_info` |
| `generateText()` | new text (here, three tags per abstract) from the course generation endpoint | `df`, `prompt_column`, `system_column` |

<hr>

## further reading {-}

- [creating knowledge graphs with LLMs](https://bratanic-tomaz.medium.com/constructing-knowledge-graphs-from-text-using-openai-functions-096a6d010c17). This blog post explains how to create knowledge graphs from text using OpenAI functions combined with LangChain and Neo4j. It highlights how large language models (LLMs) have made information extraction more accessible, providing step-by-step instructions for setting up a pipeline to extract structured information and construct a graph from unstructured data.

- [creating RAG systems with LLMs](https://medium.com/enterprise-rag/a-first-intro-to-complex-rag-retrieval-augmented-generation-a8624d70090f). This article provides a technical overview of implementing complex Retrieval Augmented Generation (RAG) systems, focusing on key concepts like chunking, query augmentation, document hierarchies, and knowledge graphs. It highlights the challenges in data retrieval, multi-hop reasoning, and query planning, while also discussing opportunities to improve RAG infrastructure for more accurate and faster information extraction.

<!-- ## exercises {-}

1. Recreate the PubMed search and subsequent analysis described in this chapter using search terms that relate to research you are involved in or are interested in. Use multiple search terms and retrieve publications over a period of several years (you may need to set `sort` = "date"). Embed the titles and visualize the changes in clustering over time using PCA or an x-axis that is the date. Discuss how research trends might evolve and reflect broader changes in the scientific community or societal challenges. Below is an example to help you:


``` r
search_results_ex <- searchPubMed(
  search_terms = c("oxidosqualene cyclase", "chemotaxonomy", "protein engineering"),
  pubmed_api_key = Sys.getenv("PUBMED_TOKEN"),
  retmax_per_term = 50,
  sort = "date"
)

search_results_ex_embed <- embedText(
  search_results_ex, column_name = "abstract"
)

runMatrixAnalysis(
  data = search_results_ex_embed,
  analysis = "pca",
  columns_w_values_for_single_analyte = colnames(search_results_ex_embed)[grep("embed", colnames(search_results_ex_embed))],
  columns_w_sample_ID_info = c("title", "journal", "term", "date")
) -> search_results_ex_embed_pca

search_results_ex_embed_pca %>%
    ggplot() +
      geom_point(aes(x = Dim_1, y = date, fill = date, shape = term), size = 5, alpha = 0.7) +
    scale_shape_manual(values = c(21, 22, 23)) +
    scale_fill_viridis() +
    scale_x_continuous(expand = c(0,1)) +
    scale_y_continuous(expand = c(0.1,0)) +
    theme_minimal()
```


2. Using the hops_components dataset, determine whether there are any major clusters of hops that are grouped by aroma. To do this, compute embeddings for the hop_aroma column of the dataset, then use a dimensional reduction (pca, if you like) to determine if any clear clusters are present.


-->


# protein language models {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/llm.png" alt="" width="100%" style="display: block; margin: auto;" />

Protein language models use the concept of an embedding, a numerical vector computed from an amino acid sequence by a model trained on large sequence databases, to convert the proteins in a dataset into vectors that can be compared and examined with PCA without first building a multiple sequence alignment. This analysis can be used to answer questions such as "Which proteins in this set have the most similar embeddings?" or "Do diterpene synthases and monoterpene synthases occupy separate regions of a PCA of their embeddings?"

<hr>

In the last chapter, we saw how language models convert text into numerical vectors so that statistical methods can be applied to language. The same idea applies to biological sequences. Protein language models are trained on vast databases of protein sequences and convert each amino acid sequence into an embedding that captures biologically meaningful patterns, including evolutionary relationships, structural features and functional properties. That makes it possible to ask of a set of proteins which ones resemble each other and whether they sort by function (for example, whether diterpene and monoterpene synthases separate from one another) without first building a multiple sequence alignment, and even for proteins with few known relatives. Questions of this kind come up in enzyme discovery and function annotation. In this chapter we retrieve sequences from NCBI, embed them with a pre-trained protein language model, and look at the embeddings with PCA. The chapters that follow (homology, alignments and phylogenies) compare proteins through their aligned sequences instead.

Running the analyses in this chapter requires three things.

1. Please ensure that your computer can load the tidyverse and phylochemistry (see "installation" in the appendix). Some functions in this chapter may prompt you to install additional R packages the first time you use them.

``` r
library(tidyverse)
library(phylochemistry)
```
2. Please create an account at and obtain an API key from https://biolm.ai/ (Login > Account > API Tokens)
3. Please create an account (you may also need to create an NVIDIA cloud account if prompted) at and obtain an API key from https://build.nvidia.com/. (To get an API key, go to: https://build.nvidia.com/meta/esm2-650m, switch "input" to python and click "Get API Key" > Generate Key)

Keep your API keys (long sequences of numbers and letters, like a password) handy for use in these analyses.

## pre-reading {-}

Please read over the following:

- [ESM3: Simulating 500 million years of evolution with a language model](https://www.evolutionaryscale.ai/blog/esm3-release#simulating-500-million-years-of-evolution). The 2024 blog article "ESM3: Simulating 500 million years of evolution with a language model" by EvolutionaryScale introduces ESM3, a revolutionary language model trained on billions of protein sequences. This article explores how ESM3 marks a major advancement in computational biology by enabling researchers to reason over protein sequences, structures, and functions. With massive datasets and powerful computational resources, ESM3 can generate entirely new proteins, including esmGFP, a green fluorescent protein that differs significantly from known natural variants. The article highlights the model's potential to transform fields like medicine, synthetic biology, and environmental sustainability by making protein design programmable. Please note the "Open Model" section of the blog, which highlights applications of ESM models in the natural sciences.

## protein embeddings {-}

Autoencoders can be trained to accept various types of inputs, such as text (as in the previous chapter), images, audio, videos, sensor data, and sequence-based information like peptides and DNA. Protein language models convert protein sequences into numerical representations that can be used for a variety of downstream tasks, such as structure prediction or function annotation. Protein language models, like their text counterparts, are trained on large datasets of protein sequences to learn meaningful patterns and relationships within the sequence data.

Protein language models offer several advantages over traditional approaches, such as multiple sequence alignments (MSAs). One major disadvantage of MSAs is that they are computationally expensive and become increasingly slow as the number of sequences grows. While language models are also computationally demanding, they are primarily resource-intensive during the training phase, whereas applying a trained language model is much faster. Protein language models can also capture both local and global sequence features, allowing them to identify complex relationships that span across different parts of a sequence. Furthermore, unlike MSAs, which rely on evolutionary information, protein language models can be applied to proteins without homologous sequences, making them suitable for analyzing sequences where little evolutionary data is available. This flexibility broadens the scope of proteins that can be effectively studied using these models.

Beyond the benefits described above, protein language models have an additional, highly important capability: the ability to capture information about connections between elements in their input, even if those elements are very distant from each other in the sequence. This capability is achieved through the use of a model architecture called a transformer, which is a more sophisticated version of an autoencoder. For example, amino acids that are far apart in the primary sequence may be very close in the 3D, folded protein structure. Proximate amino acids in 3D space can play key roles in protein stability, enzyme catalysis, or binding interactions, depending on their spatial arrangement and interactions with other residues. Embedding models with transformer architecture can effectively capture these functionally important relationships.

By adding a mechanism called an "attention mechanism" to an autoencoder, we can create a simple form of a transformer. The attention mechanism works within the encoder and decoder, allowing each element of the input (e.g., an amino acid) to compare itself to every other element, generating attention scores that weigh how much attention one amino acid should give to another. This mechanism helps capture both local and long-range dependencies in protein sequences, enabling the model to focus on important areas regardless of their position in the sequence. Attention is beneficial because it captures interactions between distant amino acids, weighs relationships to account for protein folding and interactions, adjusts focus across sequences of varying lengths, captures different types of relationships like hydrophobic interactions or secondary structures, and provides contextualized embeddings that reflect the broader sequence environment rather than just local motifs. For more on attention mechanisms, check out the further reading section of this chapter.

In this section, we will explore how to generate embeddings for protein sequences using a pre-trained protein language model and demonstrate how these embeddings can be used to analyze and visualize protein data effectively. First, we need some data. The `OSC_sequences` dataset (load it with `OSC_sequences <- getDataset("OSC_sequences")`) works well here, though the `searchNCBI()` function can also retrieve a different set of sequences. For example:


``` r
g1 <- searchNCBI(search_term = "diterpene synthase", retmax = 10)
g1@ranges@NAMES <- paste0(gsub(" .*", "", g1@ranges@NAMES), "__diterpene_synthase")

g2 <- searchNCBI(search_term = "monoterpene synthase", retmax = 10)
g2@ranges@NAMES <- paste0(gsub(" .*", "", g2@ranges@NAMES), "__monoterpene_synthase")

all_sequences <- c(g1, g2)
all_sequences <- all_sequences[all_sequences@ranges@width < 1024]
```

Once some sequences are in hand, we can embed them with the function `embedAminoAcids()`. An example is below. Note that we need to provide either a biolm API key or an NVIDIA API key, and specify which platform we wish to use. We also need to provide the amino acid sequences as an AAStringSet object. On the NVIDIA platform, the model esm2-650m will be used (note: esm2 truncates sequences longer than 1022 AA in length). bioLM offers a choice between a number of models.


``` r
all_sequences_embedded <- embedAminoAcids(
  amino_acid_stringset = all_sequences,
  biolm_api_key = readLines("path/to/biolm_api_key.txt"),
  nvidia_api_key = readLines("path/to/nvidia_api_key.txt"),
  platform = "nvidia"
)
all_sequences_embedded$product <- tolower(gsub(".*_", "", all_sequences_embedded$name))
all_sequences_embedded <- select(all_sequences_embedded, name, product, everything())
saveRDS(all_sequences_embedded, "data/protein_embeddings_example.rds")
all_sequences_embedded[1:5,1:6]
```



Nice! Once we've got the embeddings, we can run a PCA analysis to visualize them in 2D space:


``` r
all_sequences_embedded_pca <- runMatrixAnalysis(
  data = all_sequences_embedded,
  analysis = "pca",
  columns_w_values_for_single_analyte = colnames(all_sequences_embedded)[3:dim(all_sequences_embedded)[2]],
  columns_w_sample_ID_info = c("name", "product")
)
all_sequences_embedded_pca$name <- gsub(".*__", "", all_sequences_embedded_pca$name)
ggplot(all_sequences_embedded_pca) +
  geom_jitter(
    aes(x = Dim_1, y = Dim_2, fill = name),
    shape = 21, size = 5, height = 2, width = 2, alpha = 0.6
  ) +
  scale_fill_manual(values = c("maroon", "gold")) +
  theme_minimal()
```

<img src="index_files/figure-html/unnamed-chunk-720-1.png" alt="" width="100%" style="display: block; margin: auto;" />

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/14_protein_language_models.pdf){.summary-pdf target="_blank"}

A protein language model turns each amino acid sequence into an embedding, a row of numbers reflecting patterns the model learned from vast numbers of protein sequences. Proteins with similar embeddings tend to share evolutionary, structural or functional features, and because a transformer's attention mechanism relates every amino acid to every other, the embedding can reflect residues that are far apart in the sequence but close in the folded protein. Unlike a multiple sequence alignment, an embedding needs no homologous sequences and is fast to compute once the model is trained. The workflow has three steps: retrieve sequences, embed them, and run a PCA on the embedding columns to see whether proteins with different functions separate.

| Step | Function | What it is for | Arguments and settings used in this chapter |
|---|---|---|---|
| 1 | `searchNCBI()` | retrieve protein sequences from NCBI as an AAStringSet | `search_term`, `retmax` |
| 1 | (subsetting) | keep sequences short enough to embed whole, since esm2 truncates long sequences (the chapter keeps those under 1024 amino acids) | `all_sequences[all_sequences@ranges@width < 1024]` |
| 2 | `embedAminoAcids()` | embed each sequence with a pre-trained protein language model | `amino_acid_stringset`, `platform` (`"nvidia"` runs esm2-650m, bioLM offers several models), `nvidia_api_key` or `biolm_api_key` |
| 3 | `runMatrixAnalysis()` | PCA on the embedding columns to see which proteins group together | `analysis = "pca"`, `columns_w_values_for_single_analyte` (the embedding columns), `columns_w_sample_ID_info` |

<hr>

## further reading {-}

- [using protein embeddings in biochemical research](https://www.biorxiv.org/content/10.1101/2024.01.29.577750v3). This study presents a machine learning pipeline that successfully identifies and characterizes terpene synthases (TPSs), a challenging task due to the limited availability of labeled protein sequences. By combining a curated TPS dataset, advanced structural domain segmentation, and language model techniques, the authors discovered novel TPSs, including the first active enzymes in Archaea, significantly improving the accuracy of substrate prediction across TPS classes.

- [attention mechanisms and transformers explained](https://ig.ft.com/generative-ai/). This Financial Times article explains the development and workings of large language models (LLMs), emphasizing their foundation on the transformer model created by Google researchers in 2017. These models use self-attention mechanisms to understand context, allowing them to respond to subtle relationships between elements in their input, even if those elements are far from one another in the linear input sequence.

- [other types of protein language models](https://build.nvidia.com/nim?q=protein). *3D Protein Structure Prediction* deepmind / alphafold2-multimer: Predicts the 3D structure of protein complexes from amino acid sequences. deepmind / alphafold2: Predicts the 3D structure of single proteins from amino acid sequences. meta / esmfold: Predicts the 3D structure of proteins based on amino acid sequences. *Protein Embedding Generation* meta / esm2-650m: Generates protein embeddings from amino acid sequences. *Protein Sequence Design* ipd / proteinmpnn: Predicts amino acid sequences for given protein backbone structures. *Generative Protein Design* ipd / rfdiffusion: A generative model for designing protein backbones, particularly for protein binder design. *Molecule-Protein Interaction Prediction* mit / diffdock: Predicts the 3D interactions between molecules and proteins (docking simulations).

<!-- ## exercises {-}

3. Generate and visualize a set of protein embeddings. You can use the `OSC_sequences` dataset (`OSC_sequences <- getDataset("OSC_sequences")`), or you can create your own protein sequence dataset using the `searchNCBI()` function.


-->

________________________________________________________________________________________________
________________________________________________________________________________________________
________________________________________________________________________________________________

# (PART) SEQUENCE ANALYSIS {-}


# homology {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/homology2.png" alt="" width="100%" style="display: block; margin: auto;" />

Homology searching uses the concept of a statistically scored sequence alignment to find sequences in a database or set of genomes that are similar to a query, either with BLAST, which extends short local matches between the query and individual sequences, or with HMMER, which scores sequences against a profile hidden Markov model built from an alignment of a protein family or domain. This analysis can be used to answer questions such as "Which sequences in this database align to the query with an E-value below the chosen cutoff?" or "Which proteins in these genomes match the profile of this domain?"

<hr>

Homology searching asks which sequences, in a public database or in a set of genomes, are related to the one in hand. It is the first step in annotating a newly sequenced gene, in pulling every member of an enzyme family out of a group of genomes or transcriptomes, and in the workflow of the chapters that follow, where the hits from a search are aligned and then built into phylogenetic trees. BLAST and HMMER are two different means of using homology to answer such questions. However, the two techniques answer slightly different questions because they are built on different models of similarity. BLAST uses a fast heuristic, seed-and-extend approach for local alignments, scoring short exact or near-exact matches and then extending them into longer alignments. This makes BLAST very effective for finding close homologs, quickly identifying full-length similarities, and doing rapid database screening for annotations or orthologs.

HMMER, in contrast, uses profile Hidden Markov Models trained from multiple sequence alignments of a protein family or domain. These profiles capture position-specific conservation and variability, which makes HMMER more sensitive for detecting distant homology and for identifying shared domains or motifs (including catalytic domains) even when overall sequence identity is low. As a result, BLAST is typically the first pass for close matches and rapid annotation, while HMMER is preferred for domain-centric searches, remote homolog discovery, and functional inference based on conserved motifs.

## blastNCBI {-}

The `blastNCBI()` function provides a quick, programmatic way to search the NCBI database with custom sequences. Inputting a DNA sequence, the desired BLAST program (such as blastn or megablast), and a database like "core_nt" initiates a remote BLAST search directly through NCBI’s servers. The function then handles the submission, waits for the search to complete, and retrieves the results for further analysis. The output is a tibble with details about each significant hit, presenting identity percentages, gaps, and scores for matches in an accessible format ready for analysis. This function is useful for researchers needing automated access to NCBI BLAST results directly in R without needing to manually manage BLAST requests or wait on a browser. The second example builds the query with `DNAStringSet()` from Biostrings, a Bioconductor package that phylochemistry does not install. Biostrings can be added once with `BiocManager::install("Biostrings")`.


``` r
blastNCBI(
    query_sequence = "AAGCTTGGAAATATTAAGTGAACAGGGAATAGAAAGGATACAACAAAAGGGAAGAACTTAGAGCA",
    program = "blastn",
    database = "core_nt"
)

seqs <- Biostrings::DNAStringSet("AAGCTTGGAAATATTAAGTGAACAGGGAATAGAAAGGATACAACAAAAGGGAAGAACTTAGAGCA")
blastNCBI(
    query_sequence = as.character(seqs[1]),
    program = "blastn",
    database = "core_nt"
)

```

## local blast {-}

On NCBI, various sequence collections can be searched with one or more queries. However, often we want to search a custom library, or multiple libraries. For example, maybe we have downloaded some genomes of interest and want to run blast searches on them. That is what polyBlast() is designed to do. polyBlast() relies on the BLAST+ program available from [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastDocs&DOC_TYPE=Download). Download the program and then point this function to the executable via the `blast_module_directory_path` argument. The function can search multiple sequence libraries at once using multiple queries, and three blast configurations are available (the equivalents of blastn, tblastn and blastp, chosen with `blast_mode` below). Please note that searches with protein sequences or translated DNA sequences are 5–10-fold more sensitive than DNA:DNA sequence comparison.

Let's check out `polyBlast()` by looking at an example. For this example, we need to set up a few things:

* "named_subjects_list": A named list of sequence collections (often transcriptomes) to search (one fasta for each collection, often one collection for each species or accession).
* "query_in_path": One or more queries, all listed in a single fasta file.
* "sequences_of_interest_directory_path": The path to a directory where the BLAST hits will be written as individual files (this will be useful later on).
* "blast_module_directory_path": The path to the folder of BLAST+ executable.
* "blast_mode": The default shorthand is XYblastZ where X describes the subject type (`n` for nucleotide, `p` for amino acid), Y indicates whether subjects are translated (`t`) or not (`n`), and Z describes the query type (`n` or `p`). For example, `ntblastp` translates nucleotide subjects and compares them to protein queries.
* "e_value_cutoff": Hits with an e-value greater than this cutoff are discarded. Default = 1.
* "queries_in_output": TRUE/FALSE, should the queries be included in the output? Set to TRUE when the query sequences are needed for downstream analyses like tree building.
* "monolist_out_path": The path to where we want a summary file of the BLAST hits to be written.

Different BLAST modes tailor the search to the molecule types being compared. In the XYblastZ naming scheme, `nnblastn` reproduces the classic nucleotide-vs-nucleotide search (`blastn`), `ntblastp` lines up with `tblastn`, and `pnblastp` matches `blastp`. `polyBlast()` accepts only these three modes. NCBI's other programs, such as `blastx`, `megablast`, `dc-megablast` and `tblastx`, are not available through it (`megablast` can be requested from `blastNCBI()` instead). Pick the mode that matches the biology of the query and target sequences so the scoring and heuristics work in the analyst’s favor.

Once we have those things, we can set up the search (see below). There are two main outputs from the search: a list of the hits ("monolist_out", which is written to "monolist_out_path"), and the hits themselves, written as individual files to "sequences_of_interest_directory_path". These two things can be used in downstream analyses, such as alignments. The function does not return an object.


``` r
the_transcriptomes <- c(
  "/path_to/the_transcriptomes_or_proteomes/Nicotiana_glauca.fa",
  "/path_to/the_transcriptomes_or_proteomes/Nicotiana_tabacum.fa",
  "/path_to/the_transcriptomes_or_proteomes/Nicotiana_benthamiana.fa"
)

names(the_transcriptomes) <- c(
  "Nicotiana_glauca",
  "Nicotiana_tabacum",
  "Nicotiana_benthamiana"
)

polyBlast(
  named_subjects_list = the_transcriptomes,
  query_in_path = "/path_to/sequences_you_want_to_find_in_the_transcriptomes.fa",
  sequences_of_interest_directory_path = "/path_to/a_folder_for_hit_sequences/",
  blast_module_directory_path = "/path_to/the_blast_module/", # on bustalab server this is /project_data/shared/general_lab_resources/blast/
  blast_mode = "nnblastn", # one of "nnblastn", "ntblastp" or "pnblastp"
  e_value_cutoff = 1,
  queries_in_output = TRUE,
  monolist_out_path = "/path_to/a_csv_file_that_will_list_all_blast_hits.csv"
)
```

## hmmer {-}

HMM, which stands for Hidden Markov Model, is a statistical model often used in various applications involving sequences, including speech recognition, natural language processing, and bioinformatics. In the context of bioinformatics, HMMs are frequently applied for sequence similarity searching, notably in the analysis of protein or DNA sequences. When we talk about using HMMs for sequence similarity searching, we're often referring to identifying conserved patterns or domains within biological sequences. These conserved regions can be indicative of functional or structural properties of the molecule. One of the advantages of using HMMs over traditional sequence similarity searching tools like BLAST is that HMMs can be more sensitive in detecting distant homologs. They take into account the position-specific variability within a protein family, as opposed to just looking for stretches of similar sequence.

Here's a general idea of how HMMs are used for sequence similarity searching:

1. Build a library of HMM domains: In bioinformatics, a typical application is the construction of a library of HMM domains. These are HMMs built from multiple sequence alignments of a family of related proteins or genes. The alignments help highlight the conserved and variable positions in the sequence family. Once an alignment is in hand, the HMM can be 'trained' on this data. The training process estimates the probabilities of different events, like a particular amino acid (in the case of proteins) appearing at a specific position.

2. Predict domains in unknown sequences: After training, the HMMs can then score other sequences. If a sequence scores above a certain threshold, it suggests that the sequence may be a member of the protein or gene family represented by the HMM. The HMM can search databases of uncharacterized sequences. Sequences in the database that get a high score against the HMM are potential new members of the family, and thus might share similar functional or structural properties.

We can implement these two steps using the `buildDomainLibrary()` function and the `predictDomains()` function. See below:


``` r
buildDomainLibrary(
    alignment_in_paths = c(
        "/project_data/shared/kalanchoe_transporters/alignments/subset_cluster_1_amin_seqs_aligned.fa",
        "/project_data/shared/kalanchoe_transporters/alignments/subset_cluster_2_amin_seqs_aligned.fa"
    ),
    domain_library_out_path = "/project_data/shared/kalanchoe_transporters/test.hmm"
)

predictDomains(
    fasta_in_path = "/project_data/shared/kalanchoe_transporters/alignments/subset_cluster_3_amin_seqs.fa",
    domain_library_in_path = "/project_data/shared/kalanchoe_transporters/test.hmm"
)
```

<!-- ## 3D similarity {-} -->

<!-- `foldseek easy-search /project_data/shared/kalanchoe_phylogeny/protein_structures/structures/AHF22083.1.pdb /project_data/shared/kalanchoe_phylogeny/protein_structures/structures/ result.m8 /project_data/shared/kalanchoe_phylogeny/protein_structures/tmp --exhaustive-search 1` -->

## interpreting homology data {-}

Bitscore versus e-value: when the expected value becomes extremely small (for example < 1e-250), R prints it as zero and the ability to rank hits disappears. In those cases rely on the bit score, which remains informative across the full range of alignments.

The "30% identity rule-of-thumb" is too conservative. Statistically significant (E < 10−6 – 10−3) protein homologs can share less than 20% identity. E-values and bit scores (bits > 50) are far more sensitive and reliable than percent identity for inferring homology.

The expect value (E-value) can be changed in order to limit the number of hits to the most significant ones. The lower the E-value, the better the hit. The E-value is dependent on the length of the query sequence and the size of the database. For example, an alignment obtaining an E-value of 0.05 means that about 0.05 hits that good are expected by chance alone in a search of this size. For small values like this, that is close to a 5 in 100 chance. E-values are very dependent on the query sequence length and the database size. Short identical sequences may have a high E-value and may be regarded as "false positive" hits. This is often seen if one searches for short primer regions, small domain regions etc. The default threshold for the E-value on the BLAST web page is 10, the default for polyBlast is 1. Increasing this value will most likely generate more hits. Below are some rules of thumb from the CLC Genomics Workbench documentation (treat them as approximate, database-dependent guidelines):

* E-value < 1e-100 Identical sequences. Long alignments span the entire query and hit sequence.
* 1e-100 < E-value < 1e-50 Almost identical sequences. A long stretch of the query protein is matched to the database.
* 1e-50 < E-value < 1e-10 Closely related sequences, could be a domain match or similar.
* 1e-10 < E-value < 1 Could be a true homologue but it is a gray area.
* E-value > 1 Proteins are most likely not related
* E-value > 10 Hits are most likely junk unless the query sequence is very short.

reference: https://resources.qiagenbioinformatics.com/manuals/clcgenomicsworkbench/650/_E_value.html

reference: Pearson W. R. (2013). An introduction to sequence similarity ("homology") searching. Current protocols in bioinformatics, Chapter 3, Unit3.1. https://doi.org/10.1002/0471250953.bi0301s42.

* E-values and Bit-scores: Pfam-A is based around hidden Markov model (HMM) searches, as provided by the HMMER3 package. In HMMER3, like BLAST, E-values (expectation values) are calculated. The E-value is the number of hits that would be expected to have a score equal to or better than this value by chance alone. A good E-value is much less than 1. A value of 1 is what would be expected just by chance. In principle, the E-value is all that is needed to decide on the significance of a match.

E-values are dependent on the size of the database searched, so we use a second system in-house for maintaining Pfam models, based on a bit score (see below), which is independent of the size of the database searched. For each Pfam family, we set a bit score gathering (GA) threshold by hand, such that all sequences scoring at or above this threshold appear in the full alignment. It works out that a bit score of 20 equates to an E-value of approximately 0.1, and a score 25 of to approximately 0.01. From the gathering threshold both a “trusted cutoff” (TC) and a “noise cutoff” (NC) are recorded automatically. The TC is the score for the next highest scoring match above the GA, and the NC is the score for the sequence next below the GA, i.e. the highest scoring sequence not included in the full alignment.

* Sequence versus domain scores: There’s an additional wrinkle in the scoring system. HMMER3 calculates two kinds of scores, the first for the sequence as a whole and the second for the domain(s) on that sequence. The “sequence score” is the total score of a sequence aligned to the model (the HMM); the “domain score” is the score for a single domain — these two scores are virtually identical where only one domain is present on a sequence. Where there are multiple occurrences of the domain on a sequence any individual match may be quite weak, but the sequence score is the sum of all the individual domain scores, since finding multiple instances of a domain increases our confidence that that sequence belongs to that protein family, i.e. truly matches the model.

* Meaning of bit-score for non-mathematicians: A bit score of 0 means that the likelihood of the match having been emitted by the model is equal to that of it having been emitted by the Null model (by chance). A bit score of 1 means that the match is twice as likely to have been emitted by the model than by the Null. A bit score of 2 means that the match is 4 times as likely to have been emitted by the model than by the Null. So, a bit score of 20 means that the match is 2 to the power 20 times as likely to have been emitted by the model than by the Null.

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/16_homology.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/16_homology_flowchart.png" alt="Choosing a homology search. This decision flowchart starts from what a search should find and ends at one of the chapter's search functions, followed by how to judge the resulting hits. Yellow boxes are questions about the search and green boxes are recommended functions or practices." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-735)Choosing a homology search. This decision flowchart starts from what a search should find and ends at one of the chapter's search functions, followed by how to judge the resulting hits. Yellow boxes are questions about the search and green boxes are recommended functions or practices.</p>
</div>

A homology search starts with two choices. **BLAST or HMMER**: BLAST is the fast first pass for close homologs and rapid annotation, while HMMER profiles built from alignments are more sensitive for distant homologs and shared domains. **Where to search**: `blastNCBI()` sends one sequence to NCBI's servers, and `polyBlast()` searches our own genomes or transcriptomes with many queries at once, with a `blast_mode` that matches the molecule types. Hits are then judged by E-value and bit score rather than percent identity, and ranked by bit score once E-values become so small that R prints them as zero.

:::

| Function | What it does | Arguments students vary |
|---|---|---|
| `blastNCBI()` | remote BLAST of one sequence on NCBI's servers, returning a tibble of hits | `query_sequence`, `program` (`"blastn"`, `"megablast"`), `database` (`"core_nt"`) |
| `polyBlast()` | local BLAST+ search of one or more queries against several sequence collections, writing a hit list and one file per hit (returns nothing) | `named_subjects_list`, `query_in_path`, `blast_mode`, `e_value_cutoff` (default 1), `queries_in_output`, plus the paths `sequences_of_interest_directory_path`, `monolist_out_path`, `blast_module_directory_path` |
| `buildDomainLibrary()` | trains profile HMMs from multiple sequence alignments into a domain library | `alignment_in_paths`, `domain_library_out_path` |
| `predictDomains()` | scores sequences against a domain library to find likely family members | `fasta_in_path`, `domain_library_in_path` |

| Query | Subjects | `blast_mode` |
|---|---|---|
| nucleotide | nucleotide | `"nnblastn"` (classic blastn) |
| protein | nucleotide, translated | `"ntblastp"` (like tblastn) |
| protein | protein | `"pnblastp"` (like blastp) |



# alignments {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/alignments.jpeg" alt="" width="100%" style="display: block; margin: auto;" />

Multiple sequence alignment uses the concept of positional homology, placing residues inferred to share ancestry in the same column, to arrange a set of nucleotide, amino acid, or codon sequences into a matrix, which can then be assessed for gaps and conservation and trimmed before tree building. This analysis can be used to answer questions such as "Which residues in these sequences occupy corresponding positions?" or "Which columns of the alignment are mostly gaps or poorly conserved?"

<hr>

Multiple sequence alignments form the bridge between raw sequences and downstream phylogenetic analysis. An alignment answers the question of which positions in a set of related sequences correspond to one another, and the later sequence work in this book depends on that answer: the phylogenies built in the next chapter come from alignments, and so do the HMMER domain libraries in the homology chapter. In this chapter we first use `alignSequences()` to assemble consistent nucleotide, amino-acid, or codon alignments. This is easily accomplished from the monolist generated by `polyBlast()`, if the sequences were generated that way. Then we turn to `analyzeAlignment()` to diagnose gap-heavy or poorly conserved sites, interactively trim them away, and export a cleaned alignment for tree building.

## alignSequences {-}

There are, of course, many tools for aligning sequences. `alignSequences()`, from the phylochemistry toolkit, is designed to be flexible: it will align nucleotide, amino-acid, or codon sequences, and it can restrict the alignment to any subset of records in the BLAST monolist. If `polyBlast()` has already been run, most of the inputs outlined below should be ready to go. The function writes the aligned FASTA to `alignment_out_path` and returns nothing (invisibly).

* `"monolist"`: a data frame where each row represents a hit of interest. It must contain an `accession` column whose values match individual FASTA files in `sequences_of_interest_directory_path`. The helper `readMonolist()` returns this object from the CSV generated by `polyBlast()`.
* `"subset"`: the name of a logical column in the monolist (for example `subset_all`). Only rows where that column is `TRUE` are aligned. Create additional `subset_*` columns for multiple alignment configurations.
* `"alignment_out_path"`: full file path (including filename) for the alignment that will be written, e.g. `/tmp/my_alignment.fa`. Existing files at this path are overwritten.
* `"sequences_of_interest_directory_path"`: directory that stores one FASTA per accession, as produced by `polyBlast()`. The function normalizes the path internally, so either absolute or relative locations are fine.
* `"input_sequence_type"`: set to `"nucl"` when the subject FASTA files contain nucleotide sequences and `"amin"` for amino-acid sequences. Codon alignments start from nucleotides, while amino-acid alignments can start from either input type (translation happens automatically when needed).
* `"mode"`: chooses the alignment strategy. `"nucl_align"` performs a straight nucleotide multiple sequence alignment. `"amin_align"` aligns amino-acid sequences (translated from nucleotides if required). `"codon_align"` translates to protein, aligns there, and then projects the alignment back to nucleotides. `"fragment_align"` is reserved for fragment-to-fragment workflows and currently expects a base fragment defined via `base_fragment`.
* `"base_fragment"`: optional path to a FASTA file containing the fragment that other sequences should be aligned against. Only used when `mode = "fragment_align"`.


``` r
alignSequences(
  monolist = readMonolist("/path_to/a_csv_file_that_will_list_all_blast_hits.csv"),
  subset = "subset_all",
  alignment_out_path = "/path_to/a_folder_for_alignments/subset_all_amin_seqs_aligned.fa",
  sequences_of_interest_directory_path = "/path_to/a_folder_for_hit_sequences/",
  input_sequence_type = "amin",
  mode = "amin_align",
  base_fragment = NULL
)
```

## analyzeAlignment {-}

Once an alignment is on disk, `analyzeAlignment()` helps decide which positions to keep before phylogeny building. It reads a FASTA alignment, profiles each column for gap content and conservation, and launches a Shiny interface for tuning thresholds while inspecting the original and trimmed alignments alongside neighbor-joining trees. The function returns the trimmed alignment (as a `DNAStringSet` or `AAStringSet`) invisibly and also writes it to `<alignment_in_path>_trimmed`.

* `"alignment_in_path"`: path to the FASTA alignment to review. This is typically the file produced by `alignSequences()`, e.g. `/tmp/subset_all_amin_seqs_aligned.fa`.
* `"type"`: `"DNA"` for nucleotide alignments or `"AA"` for amino acids. This determines how the alignment is read, which tree scaffold is built, and which Biostrings container is used when writing the trimmed alignment.
* `"jupyter"`: set to `TRUE` when launching from a Jupyter environment so the app claims an available internal port and prints the connection URL. Leave at the default `FALSE` for regular RStudio or terminal sessions.

The interface plots gap percentages and conservation across the alignment, highlights the positions that survive the current filters, and previews the trimmed tree. Clicking **Return Trimmed Alignment & Close App** writes the filtered alignment to `<alignment_in_path>_trimmed` (with `_trimmed` appended) and returns it to the caller.


``` r
analyzeAlignment(
  alignment_in_path = "/path_to/a_folder_for_alignments/subset_all_amin_seqs_aligned.fa",
  type = "AA",
  jupyter = FALSE
)
```

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/17_alignments.pdf){.summary-pdf target="_blank"}

Building an alignment takes two steps. `alignSequences()` aligns the hits chosen by a logical `subset` column of the `polyBlast()` monolist, with `mode` set to nucleotide, amino-acid or codon alignment. `analyzeAlignment()` then profiles each column for gaps and conservation, lets us tune the trimming thresholds interactively, and writes the trimmed alignment to `<alignment_in_path>_trimmed`, ready for tree building.

| Function | What it does | Arguments students vary |
|---|---|---|
| `readMonolist()` | reads the hit-list CSV written by `polyBlast()` | the CSV path |
| `alignSequences()` | aligns the monolist rows where the `subset` column is `TRUE` and writes an aligned FASTA | `subset`, `input_sequence_type` (`"nucl"`, `"amin"`), `mode` (`"nucl_align"`, `"amin_align"`, `"codon_align"`, `"fragment_align"` with `base_fragment`), `alignment_out_path`, `sequences_of_interest_directory_path` |
| `analyzeAlignment()` | Shiny app for trimming gap-heavy or poorly conserved columns, returning the trimmed alignment | `alignment_in_path`, `type` (`"DNA"`, `"AA"`), `jupyter` (`TRUE` in Jupyter) |



# phylogenies {-}

Phylogenetic tree building uses the concept of a branching model of descent to represent the evolutionary relationships among species or genes, either by pruning an existing published tree to the species of interest or by inferring a tree from a sequence alignment with neighbor joining or maximum likelihood, after which the tree can be plotted, collapsed to a higher taxonomic level, and displayed alongside trait data. This analysis can be used to answer questions such as "Which of these sequences are most closely related in the inferred tree?" or "In which clades of this tree does this compound class occur?"

<hr>

A phylogeny is a tree of evolutionary relationships, and it answers a question that comes up whenever chemistry is compared across species or genes: which of these are close relatives, and which share a common ancestor only far back? Chemical traits are inherited along those branches, so a tree is the backdrop for asking where in the plant kingdom a group of compounds appears, as in the chemical bloom example at the end of this chapter. Trees of species can be built from an existing published phylogeny, while trees of genes, such as an enzyme family found with the homology searches and aligned in the alignments chapter, are built from the sequences themselves. This chapter covers both routes with `buildTree()`, then shows how to plot a tree, collapse it to a higher taxonomic level, and draw traits beside it. The next chapter uses these trees to ask how the traits evolved.

## buildTree {-}

This function is a Swiss Army knife for tree building. It takes as input alignments or existing phylogenies from which to derive a phylogeny of interest, it can use neighbor-joining or maximum likelihood methods (with model optimization), it can run bootstrap replicates, and it can calculate ancestral sequence states. To illustrate, let's look at some examples:

### newick input {-}

Let's use the Busta lab's plant phylogeny [derived from Qian et al., 2016] to build a phylogeny with five species in it.


``` r
tree <- buildTree(
  scaffold_type = "newick",
  scaffold_in_path = "https://thebustalab.github.io/data/plant_phylogeny.newick",
  members = c("Sorghum_bicolor", "Zea_mays", "Setaria_viridis", "Arabidopsis_thaliana", "Amborella_trichopoda")
)
## Pro tip: most tree read/write functions reset node numbers. Fortify your tree and save it as a csv file to preserve node numbering.

tree
## 
## Phylogenetic tree with 5 tips and 4 internal nodes.
## 
## Tip labels:
##   Amborella_trichopoda, Zea_mays, Sorghum_bicolor, Setaria_viridis, Arabidopsis_thaliana
## Node labels:
##   , , , 
## 
## Rooted; includes branch length(s).

plot(tree)
```

<img src="index_files/figure-html/unnamed-chunk-751-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Cool! We got our phylogeny. What happens if we want to build a phylogeny that has a species on it that isn't in our scaffold? For example, what if we want to build a phylogeny that includes *Arabidopsis neglecta*? We can include that name in our list of members:


``` r
tree <- buildTree(
  scaffold_type = "newick",
  scaffold_in_path = "https://thebustalab.github.io/data/plant_phylogeny.newick",
  members = c("Sorghum_bicolor", "Zea_mays", "Setaria_viridis", "Arabidopsis_neglecta", "Amborella_trichopoda")
)
## IMPORTANT: Some species substitutions or removals were made as part of buildTree. Run build_tree_substitutions() to see them all.
## Pro tip: most tree read/write functions reset node numbers. Fortify your tree and save it as a csv file to preserve node numbering.

tree
## 
## Phylogenetic tree with 5 tips and 4 internal nodes.
## 
## Tip labels:
##   Amborella_trichopoda, Zea_mays, Sorghum_bicolor, Setaria_viridis, Arabidopsis_neglecta
## Node labels:
##   , , , 
## 
## Rooted; includes branch length(s).

plot(tree)
```

<img src="index_files/figure-html/unnamed-chunk-752-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Note that `buildTree` informs us: "Scaffold newick tip Arabidopsis_thaliana substituted with Arabidopsis_neglecta". This means that *Arabidopsis neglecta* was grafted onto the tip originally occupied by *Arabidopsis thaliana*. This behavior is useful when operating on a large phylogenetic scale (i.e. where *exact* phylogeny topology is not critical below the family level). However, if a person is interested in using an existing newick tree as a scaffold for a phylogeny where genus-level topology *is* critical, then beware! That message is a sign that the scaffold may not be appropriate. When operating at the genus level, sequence data is probably the better basis for building the phylogeny anyway. So let's look at how to do that:

### alignment input {-}

Arguments in this case are:

* "scaffold_type": "amin_alignment" or "nucl_alignment" for amino acids or nucleotides.
* "scaffold_in_path": path to the fasta file that contains the alignment from which the tree will be built.
* "ml": Logical, TRUE to use maximum likelihood, FALSE if not, in which case neighbor joining will be used.
* "model_test": if "ml" is TRUE, should buildTree test different maximum likelihood models and then use the "best" one? 
* "bootstrap": TRUE or FALSE, whether bootstrap values should appear on the nodes.
* "ancestral_states": TRUE or FALSE, should buildTree() compute the ancestral sequence at each node?
* "root": NULL, or the name of an accession that should form the root of the tree.


``` r
buildTree(
  scaffold_type = "amin_alignment",
  scaffold_in_path = "/path_to/a_folder_for_alignments/all_amin_seqs.fa",
  ml = FALSE, 
  model_test = FALSE,
  bootstrap = FALSE,
  ancestral_states = FALSE,
  root = NULL
)
```

## plotting trees {-}

There are several approaches to plotting trees. A simple one is using the base `plot` function:


``` r
test_tree_small <- buildTree(
  scaffold_type = "newick",
  scaffold_in_path = "https://thebustalab.github.io/data/plant_phylogeny.newick",
  members = c("Sorghum_bicolor", "Zea_mays", "Setaria_viridis")
)
## Pro tip: most tree read/write functions reset node numbers. Fortify your tree and save it as a csv file to preserve node numbering.

plot(test_tree_small)
```

<img src="index_files/figure-html/unnamed-chunk-754-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Though this can get messy when there are lots of tip labels:


``` r
plant_species <- read_csv("https://thebustalab.github.io/data/plant_species.csv", show_col_types = FALSE)
set.seed(122)
test_tree_big <- buildTree(
  scaffold_type = "newick",
  scaffold_in_path = "https://thebustalab.github.io/data/plant_phylogeny.newick",
  members = plant_species$Genus_species[abs(floor(rnorm(60)*100000))]
)

plot(test_tree_big)
```

<img src="index_files/figure-html/unnamed-chunk-755-1.png" alt="" width="100%" style="display: block; margin: auto;" />

One solution is to use `ggtree`, which by default doesn't show tip labels. `plot` can do that too, but `ggtree` does a bunch of other useful things, so we recommend it:


``` r
library(ggtree)
ggtree(test_tree_big)
```

<img src="index_files/figure-html/unnamed-chunk-756-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Another convenient function is ggplot's `fortify`. This will convert a `phylo` object into a data frame:


``` r
test_tree_big_fortified <- fortify(test_tree_big)
test_tree_big_fortified
## # A tbl_tree abstraction: 101 × 9
## # which can be converted to treedata or phylo 
## # via as.treedata or as.phylo
##    parent  node branch.length label isTip     x     y branch
##     <int> <int>         <dbl> <chr> <lgl> <dbl> <dbl>  <dbl>
##  1     54     1          83.0 Wolf… TRUE   188.     1   147.
##  2     54     2          83.0 Spat… TRUE   188.     2   147.
##  3     55     3         138.  Dios… TRUE   188.     3   120.
##  4     58     4          42.7 Bulb… TRUE   188.     5   167.
##  5     58     5          42.7 Ober… TRUE   188.     6   167.
##  6     59     6          32.0 Poma… TRUE   188.     7   172.
##  7     59     7          32.0 Teli… TRUE   188.     8   172.
##  8     56     8         135.  Cala… TRUE   188.     4   121.
##  9     61     9         147.  Pepe… TRUE   188.     9   115.
## 10     62    10         121.  Endl… TRUE   188.    10   128.
## # ℹ 91 more rows
## # ℹ 1 more variable: angle <dbl>
```
`ggtree` can still plot this dataframe, and it allows metadata to be stored in a human readable format by using mutating joins (as in the example below). This metadata can be plotted with standard ggplot geoms, and these dataframes can also conveniently be saved as .csv files:


``` r

## Note that "plant_species" comes with the phylochemistry source.

test_tree_big_fortified_w_data <- left_join(test_tree_big_fortified, plant_species, by = c("label" = "Genus_species"))

test_tree_big_fortified_w_data
## # A tbl_tree abstraction: 101 × 14
## # which can be converted to treedata or phylo 
## # via as.treedata or as.phylo
##    parent  node branch.length label isTip     x     y branch
##     <int> <int>         <dbl> <chr> <lgl> <dbl> <dbl>  <dbl>
##  1     54     1          83.0 Wolf… TRUE   188.     1   147.
##  2     54     2          83.0 Spat… TRUE   188.     2   147.
##  3     55     3         138.  Dios… TRUE   188.     3   120.
##  4     58     4          42.7 Bulb… TRUE   188.     5   167.
##  5     58     5          42.7 Ober… TRUE   188.     6   167.
##  6     59     6          32.0 Poma… TRUE   188.     7   172.
##  7     59     7          32.0 Teli… TRUE   188.     8   172.
##  8     56     8         135.  Cala… TRUE   188.     4   121.
##  9     61     9         147.  Pepe… TRUE   188.     9   115.
## 10     62    10         121.  Endl… TRUE   188.    10   128.
## # ℹ 91 more rows
## # ℹ 6 more variables: angle <dbl>, Phylum <chr>,
## #   Order <chr>, Family <chr>, Genus <chr>, species <chr>

ggtree(test_tree_big_fortified_w_data) + 
  geom_point(
    data = filter(test_tree_big_fortified_w_data, isTip == TRUE),
    aes(x = x, y = y, fill = Order), size = 3, shape = 21, color = "black") +
  geom_text(
    data = filter(test_tree_big_fortified_w_data, isTip == TRUE),
    aes(x = x, y = y, label = y), size = 2, color = "white") +
  geom_tiplab(aes(label = label), offset = 10, size = 2) +
  theme_void() +
  scale_fill_manual(values = discrete_palette) +
  coord_cartesian(xlim = c(0,280)) +
  theme(
    legend.position = c(0.15, 0.75)
  )
```

<img src="index_files/figure-html/unnamed-chunk-758-1.png" alt="" width="100%" style="display: block; margin: auto;" />

## collapseTree {-}

Sometimes we want to view a tree at a higher level of taxonomical organization, or some other higher level. This can be done easily using the `collapseTree` function. It takes two arguments: an un-fortified tree (`tree`), and a two-column data frame (`associations`). In the first column of the data frame are all the tip labels of the tree, and in the second column is the higher level of organization to which each tip belongs. The function will prune the tree so that only one member of the higher level of organization is included in the output. For example, let's look at the tree from the previous section at the family level:


``` r
collapseTree(
  tree = test_tree_big,
  associations = data.frame(
    tip.label = test_tree_big$tip.label,
    family = plant_species$Family[match(test_tree_big$tip.label, plant_species$Genus_species)]
  )
) -> test_tree_big_families
## Branch lengths have been set to one.

ggtree(test_tree_big_families) + geom_tiplab() + coord_cartesian(xlim = c(0,300))
```

<img src="index_files/figure-html/unnamed-chunk-759-1.png" alt="" width="100%" style="display: block; margin: auto;" />

## trees and traits {-}

To plot traits alongside a tree, we can use ggtree in combination with ggplot. Here is an example. First, we make the tree:


``` r
chemical_bloom_tree <- buildTree(
  scaffold_type = "newick",
  scaffold_in_path = "http://thebustalab.github.io/data/angiosperms.newick",
  members = unique(chemical_blooms$label)
)
```

Next we join the tree with the data:

``` r
data <- left_join(fortify(chemical_bloom_tree), chemical_blooms)
## Joining with `by = join_by(label)`
head(data)
## # A tibble: 6 × 18
##   parent  node branch.length label  isTip     x     y branch
##    <int> <int>         <dbl> <chr>  <lgl> <dbl> <dbl>  <dbl>
## 1     80     1         290.  Ginkg… TRUE   352.     1   207.
## 2     81     2         267.  Picea… TRUE   352.     2   219.
## 3     81     3         267.  Cupre… TRUE   352.     3   219.
## 4     84     4         135.  Eryth… TRUE   352.     5   285.
## 5     86     5          16.2 Iris_… TRUE   352.     6   344.
## 6     86     6          16.2 Iris_… TRUE   352.     7   344.
## # ℹ 10 more variables: angle <dbl>, Alkanes <dbl>,
## #   Sec_Alcohols <dbl>, Others <dbl>, Fatty_acids <dbl>,
## #   Alcohols <dbl>, Triterpenoids <dbl>, Ketones <dbl>,
## #   Other_compounds <dbl>, Aldehydes <dbl>
```

Now we can plot the tree:

``` r
tree_plot <- ggtree(data) +
  geom_tiplab(
    align = TRUE, hjust = 1, offset = 350,
    geom = "label", label.size = 0, size = 3
  ) +
  scale_x_continuous(limits = c(0,750))
```

IMPORTANT! When we plot the traits, we need to reorder whatever is on the shared axis (in this case, the y axis) so that it matches the order of the tree. In this case, we need to reorder the species names so that they match the order of the tree. We can do this by using the `reorder` function, which takes two arguments: the thing to be reordered, and the thing to be reordered by. In this case, we want to reorder the species names by their y coordinate on the tree. We can do this by using the `y` column of the data frame that we created when we fortified the tree. We can then plot the traits:


``` r
trait_plot <- ggplot(
    data = pivot_longer(
      dplyr::filter(data, isTip == TRUE),
      cols = 10:18, names_to = "compound", values_to = "abundance"
    ),
    aes(x = compound, y = reorder(label, y), size = abundance)
  ) +
  geom_point() +
  scale_y_discrete(name = "") +
  theme(
    plot.margin = unit(c(1,1,1,1), "cm")
  )
```

Finally, we can plot the two plots together using `plot_grid`. It is important to manually inspect the tree tips and the y axis text to make sure that everything lines up. We don't want to be plotting the abundance of one species on the y axis of another species. In this case, everything looks good:


``` r
library(cowplot)
plot_grid(
  tree_plot,
  trait_plot,
  nrow = 1, align = "h", axis = "tb"
)
```

<img src="index_files/figure-html/unnamed-chunk-764-1.png" alt="" width="100%" style="display: block; margin: auto;" />


Once our manual inspection is complete, we can make a new version of the plot in which the y axis text is removed from the trait plot and we can reduce the margin on the left side of the trait plot to make it look nicer:


``` r
tree_plot <- ggtree(data) +
  geom_tiplab(
    align = TRUE, hjust = 1, offset = 350,
    geom = "label", label.size = 0, size = 3
  ) +
  scale_x_continuous(limits = c(0,750))

trait_plot <- ggplot(
    data = pivot_longer(
      filter(data, isTip == TRUE),
      cols = 10:18, names_to = "compound", values_to = "abundance"
    ),
    aes(x = compound, y = reorder(label, y), size = abundance)
  ) +
  geom_point() +
  scale_y_discrete(name = "") +
  theme(
    axis.text.y = element_blank(),
    plot.margin = unit(c(1,1,1,-1.5), "cm")
  )

plot_grid(
  tree_plot,
  trait_plot,
  nrow = 1, align = "h", axis = "tb"
)
```

<img src="index_files/figure-html/unnamed-chunk-765-1.png" alt="" width="100%" style="display: block; margin: auto;" />

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/18_phylogenies.pdf){.summary-pdf target="_blank"}

::: {.summary-top}

<div class="figure" style="text-align: center">
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/18_phylogenies_flowchart.png" alt="Choosing how to build a tree. This decision flowchart starts from what the tips of the tree will be and ends at a recommended scaffold_type for buildTree. Yellow boxes are questions about the tree and green boxes are recommended settings." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-766)Choosing how to build a tree. This decision flowchart starts from what the tips of the tree will be and ends at a recommended scaffold_type for buildTree. Yellow boxes are questions about the tree and green boxes are recommended settings.</p>
</div>

Building a tree starts with one decision: **what the tree is built from.** A newick scaffold is quick for species when only the relationships above the family level matter, and `buildTree()` grafts a species missing from the scaffold onto a relative's tip, so its messages are worth reading. When genus-level topology matters, or when the tips are genes, the tree should come from a sequence alignment instead, by neighbor joining or by maximum likelihood. Once built, a tree is plotted with `ggtree()`, joined to data after `fortify()`, collapsed to a higher level with `collapseTree()`, and drawn beside its traits, where the trait axis must be reordered to match the tree and the tree tips and trait labels checked by eye to confirm they line up.

:::

| Function | What it is for | Settings students vary |
|---|---|---|
| `buildTree()` from a newick scaffold | a tree of species pruned from an existing phylogeny | `scaffold_type = "newick"`, `scaffold_in_path`, `members` |
| `buildTree()` from an alignment | a tree built from aligned sequences | `scaffold_type` (`"amin_alignment"` or `"nucl_alignment"`), `scaffold_in_path`, `ml` (`TRUE` for maximum likelihood, `FALSE` for neighbor joining), `model_test`, `bootstrap`, `ancestral_states`, `root` |
| `plot()` | a quick look at a small tree | none |
| `ggtree()` | plotting a tree with ggplot layers | add `geom_tiplab()` with `offset`, `align`, `size` |
| `fortify()` + `left_join()` | turning a tree into a data frame and adding metadata by tip label | `by = c("label" = ...)` |
| `collapseTree()` | one tip per higher group (for example, per family) | `tree`, `associations` (tip labels, then group) |
| `reorder(label, y)` | putting trait rows in the same order as the tree tips | the column to reorder and the tree's `y` |
| `plot_grid()` | the tree and the trait plot side by side | `nrow = 1`, `align = "h"`, `axis = "tb"` |



# phylogenetic analyses {-}

Phylogenetic comparative analysis uses the concept of shared ancestry, as described by a phylogenetic tree, to account for the non-independence of related species in trait data, measuring phylogenetic signal, testing correlations between traits with independent contrasts, and estimating ancestral trait values. This analysis can be used to answer questions such as "Do closely related species in this tree have more similar values of this trait than distantly related species?", "Are these two traits correlated after accounting for shared ancestry?", or "What value of this trait is estimated for the ancestor at this node?"

<hr>

Once a tree is built, it can be used to ask how traits evolved. Three questions come up whenever chemistry is compared across species: do close relatives have similar trait values (phylogenetic signal), are two traits related once shared ancestry is taken into account (independent contrasts), and what trait values did the ancestors probably have (ancestral trait reconstruction)? These questions matter because related species are not independent data points: two sister species may share a compound simply because both inherited it from the same ancestor. This chapter answers all three with the chemical bloom data and the angiosperm tree from the previous chapter. We start with a wrapper function, `runPhylogeneticAnalyses()`, that runs these phylogenetic comparative analyses in one call, then take each analysis in turn.


``` r
chemical_bloom_tree <- buildTree(
  scaffold_type = "newick",
  scaffold_in_path = "http://thebustalab.github.io/data/angiosperms.newick",
  members = unique(chemical_blooms$label)
)

runPhylogeneticAnalyses(
    traits = pivot_longer(chemical_blooms[,1:4], cols = c(3:4), names_to = "trait", values_to = "value"),
    column_w_names_of_tiplabels = "label",
    column_w_names_of_traits = "trait",
    column_w_values_for_traits = "value",
    tree = chemical_bloom_tree
)
## # A tibble: 310 × 17
##    parent  node branch.length label isTip     x     y branch
##     <int> <dbl>         <dbl> <chr> <lgl> <dbl> <dbl>  <dbl>
##  1     80     1         290.  Gink… TRUE   352.     1   207.
##  2     80     1         290.  Gink… TRUE   352.     1   207.
##  3     81     2         267.  Pice… TRUE   352.     2   219.
##  4     81     2         267.  Pice… TRUE   352.     2   219.
##  5     81     3         267.  Cupr… TRUE   352.     3   219.
##  6     81     3         267.  Cupr… TRUE   352.     3   219.
##  7     84     4         135.  Eryt… TRUE   352.     5   285.
##  8     84     4         135.  Eryt… TRUE   352.     5   285.
##  9     86     5          16.2 Iris… TRUE   352.     6   344.
## 10     86     5          16.2 Iris… TRUE   352.     6   344.
## # ℹ 300 more rows
## # ℹ 9 more variables: angle <dbl>, trait <chr>,
## #   value <dbl>, trait_type <chr>,
## #   phylogenetic_signal_k_value <dbl>,
## #   phylogenetic_signal_k_p_value <dbl>,
## #   phylogenetic_signal_lambda_value <dbl>,
## #   phylogenetic_signal_lambda_p_value <dbl>, pic <dbl>
```


For all the below, there are some structural requirements: (i) the tree needs to be a phylo object, (ii) the traits need to be a long-format data.frame, with one column of species names, one column naming the trait and one column holding its value (`pivot_longer()` makes this from a wide table, as in the examples below), and (iii) the species names must exactly match the tip labels of the tree (though they don't have to be in the same order), for example:


``` r
chemical_bloom_tree <- buildTree(
  scaffold_type = "newick",
  scaffold_in_path = "http://thebustalab.github.io/data/angiosperms.newick",
  members = unique(chemical_blooms$label)
)
## IMPORTANT: Some species substitutions or removals were made as part of buildTree. Run build_tree_substitutions() to see them all.
## Pro tip: most tree read/write functions reset node numbers. Fortify your tree and save it as a csv file to preserve node numbering.
```

## phylogeneticSignal {-}

Phylogenetic signal is a measure of the degree to which related species share similar trait values. It is used to determine whether a trait has evolved in a manner that is consistent with the species' evolutionary history. `phylochemistry` provides the `phylogeneticSignal` function, which can be used to calculate phylogenetic signal for a given set of traits and a phylogenetic tree. Here is an example:


``` r
phylogeneticSignal(
  traits = pivot_longer(chemical_blooms, cols = c(2:10), names_to = "compound", values_to = "value"),
  column_w_names_of_tiplabels = "label",
  column_w_names_of_traits = "compound",
  column_w_values_for_traits = "value",
  tree = chemical_bloom_tree
)
##             trait trait_type n_species number_of_levels
## 1         Alkanes continuous        78               NA
## 2    Sec_Alcohols continuous        78               NA
## 3          Others continuous        78               NA
## 4     Fatty_acids continuous        78               NA
## 5        Alcohols continuous        78               NA
## 6   Triterpenoids continuous        78               NA
## 7         Ketones continuous        78               NA
## 8 Other_compounds continuous        78               NA
## 9       Aldehydes continuous        78               NA
##   evolutionary_transitions_observed
## 1                                NA
## 2                                NA
## 3                                NA
## 4                                NA
## 5                                NA
## 6                                NA
## 7                                NA
## 8                                NA
## 9                                NA
##   median_evolutionary_transitions_in_randomization
## 1                                               NA
## 2                                               NA
## 3                                               NA
## 4                                               NA
## 5                                               NA
## 6                                               NA
## 7                                               NA
## 8                                               NA
## 9                                               NA
##   minimum_evolutionary_transitions_in_randomization
## 1                                                NA
## 2                                                NA
## 3                                                NA
## 4                                                NA
## 5                                                NA
## 6                                                NA
## 7                                                NA
## 8                                                NA
## 9                                                NA
##   evolutionary_transitions_in_randomization
## 1                                        NA
## 2                                        NA
## 3                                        NA
## 4                                        NA
## 5                                        NA
## 6                                        NA
## 7                                        NA
## 8                                        NA
## 9                                        NA
##   phylogenetic_signal_k_value phylogenetic_signal_k_p_value
## 1                 0.060905743                         0.186
## 2                 2.045611108                         0.001
## 3                 0.029719595                         0.711
## 4                 0.067575546                         0.318
## 5                 0.053729903                         0.353
## 6                 0.566806846                         0.001
## 7                 0.239488396                         0.030
## 8                 0.018420367                         0.868
## 9                 0.008596969                         0.928
##   phylogenetic_signal_lambda_value
## 1                           0.4522
## 2                           0.9999
## 3                           0.0001
## 4                           0.0001
## 5                           0.0001
## 6                           0.9999
## 7                           0.7874
## 8                           0.0001
## 9                           0.0001
##   phylogenetic_signal_lambda_p_value
## 1                             0.3748
## 2                             0.0000
## 3                             1.0000
## 4                             1.0000
## 5                             1.0000
## 6                             0.0000
## 7                             0.0450
## 8                             1.0000
## 9                             1.0000
```

## independentContrasts {-}

Phylogenetic independent contrasts are a method for analyzing the relationship between two or more traits while taking into account the evolutionary history of the species being studied. This method involves transforming the data into "independent contrasts" to remove the effects of shared ancestry, allowing for more accurate analysis of the relationship between traits. `phylochemistry` provides the `independentContrasts` function to calculate phylogenetic independent contrasts for a given set of traits and a phylogenetic tree. Here is an example of calculating independent contrasts for an example dataset.


``` r
contrasts <- independentContrasts(
  traits = pivot_longer(chemical_blooms, cols = c(2:10), names_to = "compound", values_to = "value"),
  column_w_names_of_tiplabels = "label",
  column_w_names_of_traits = "compound",
  column_w_values_for_traits = "value",
  tree = chemical_bloom_tree
)

# buildLinearModel(
#   data = contrasts,
#   formula = "Fatty_acids = Alkanes + 0"
# ) -> model
# 
# ggplot(model$data) +
#   geom_point(aes(x = input_x, y = input_y)) +
#   geom_line(aes(x = model_x, model_y))
```

## ancestralTraits {-}

Ancestral trait reconstruction is a method to infer the characteristics (or "traits") of ancestral organisms based on the traits of their modern descendants. By examining the traits of present-day species and using phylogenetic trees, we can estimate or "reconstruct" the traits of common ancestors. This method can be applied to various types of traits, including continuously varying and discrete traits. Ancestral trait reconstruction helps us gain insights into the evolutionary processes and the historical transitions that led to current biodiversity. `phylochemistry` provides the function `ancestralTraits` to perform these operations. Note that `ancestralTraits` is different from `buildTree`'s "ancestral_states". "ancestral_states" estimates ancestral sequence states at phylogeny nodes, while `ancestralTraits` will estimate the traits of an ancestor, given the traits of extant species that are present on the leaves of a phylogeny. Here is an example. Please note that ancestralTraits accepts data in a long-style data frame.


``` r
anc_traits_tree <- ancestralTraits(
  traits = pivot_longer(chemical_blooms, cols = -1),
  column_w_names_of_tiplabels = "label",
  column_w_names_of_traits = "name",
  column_w_values_for_traits = "value",
  tree = chemical_bloom_tree
)
head(anc_traits_tree)
## # A tibble: 6 × 11
##   parent  node branch.length label  isTip     x     y branch
##    <int> <dbl>         <dbl> <chr>  <lgl> <dbl> <dbl>  <dbl>
## 1     80     1          290. Ginkg… TRUE   352.     1   207.
## 2     80     1          290. Ginkg… TRUE   352.     1   207.
## 3     80     1          290. Ginkg… TRUE   352.     1   207.
## 4     80     1          290. Ginkg… TRUE   352.     1   207.
## 5     80     1          290. Ginkg… TRUE   352.     1   207.
## 6     80     1          290. Ginkg… TRUE   352.     1   207.
## # ℹ 3 more variables: angle <dbl>, trait <chr>, value <dbl>
```

In addition to providing ancestral state estimations, there is also a function for plotting those estimations on a phylogeny: `geom_ancestral_pie`. Here is an example. `pie_size` is the size of the pie chart that will be plotted at each node. `geom_ancestral_pie` relies on having columns in its input called `trait` and `value`, such as those output by `ancestralTraits`. Note that an object passed to ggtree() with duplicate node names requires the `distinct` function to remove the duplicates, otherwise geom_ancestral_pie will get confused about where to place the pies.


``` r
library(ggtree)
ggtree(
  distinct(anc_traits_tree, node, .keep_all = TRUE)
) +
  geom_ancestral_pie(
    data = filter(anc_traits_tree, isTip == FALSE),
    pie_size = 0.1, pie_alpha = 1
  ) +
  geom_tiplab(offset = 20, align = TRUE) +
  scale_x_continuous(limits = c(0,650)) +
  theme_void()
```

<img src="index_files/figure-html/unnamed-chunk-790-1.png" alt="" width="100%" style="display: block; margin: auto;" />

<hr>

## chapter summary {-}

[Download this summary as a one-page PDF](https://thebustalab.github.io/integrated_bioanalytics/summary_sheets/19_phylogenetic_analysis.pdf){.summary-pdf target="_blank"}

The four analysis functions in this chapter take the same inputs: a tree as a `phylo` object, and a long table of traits with one column of species names that match the tree's tip labels exactly. Choosing among the analyses is a matter of choosing the question. **Phylogenetic signal** asks whether related species share similar trait values. **Independent contrasts** remove the effects of shared ancestry before two traits are compared. **Ancestral trait reconstruction** estimates the trait values of ancestors at the tree's nodes. It is not the same as `buildTree()`'s `ancestral_states` in the phylogenies chapter, which computes ancestral sequences.

| Function | Question it answers | Settings students vary |
|---|---|---|
| `runPhylogeneticAnalyses()` | the comparative analyses in one call | `traits`, `column_w_names_of_tiplabels`, `column_w_names_of_traits`, `column_w_values_for_traits`, `tree` |
| `phylogeneticSignal()` | do close relatives have similar trait values? | the same five arguments |
| `independentContrasts()` | are two traits related once shared ancestry is removed? | the same five arguments |
| `ancestralTraits()` | what trait values did the ancestors have? | the same five arguments |
| `geom_ancestral_pie()` | pie charts of the ancestral estimates at each node of a `ggtree()` plot | `data = filter(anc_traits_tree, isTip == FALSE)`, `pie_size`, `pie_alpha` |

The long trait table is made with `pivot_longer()`, and a tree passed to `ggtree()` for ancestral pies first needs duplicate nodes removed with `distinct(anc_traits_tree, node, .keep_all = TRUE)`.


________________________________________________________________________________________________
________________________________________________________________________________________________
________________________________________________________________________________________________


# (PART) ANALYTICAL REPORTS {-}

<!-- start WRITING -->

<!-- # overview {-} -->

<!-- For your final project in this course you will use the techniques we have learned in class to analyze a large dataset, prepare high quality figures, and write a miniature manuscript describing the results: -->

<!-- ```{r fig.align='center', echo=FALSE, include=identical(knitr:::pandoc_to(), 'html'), results="markup"} -->
<!-- knitr:::include_graphics('https://thebustalab.github.io/integrated_bioanalytics/images/project_overview.png', dpi = NA) -->
<!-- ``` -->

<!-- 1. **Find a data set: Large!** >10ish variables, >5ish categories -->
<!-- + Sources: your research supervisor, CHEM5725 database spreadsheet, Google searches, Kaggle.com! -->
<!-- + Relevant to your research or interests (ideally). -->
<!-- + Requires approval from Dr. Busta. -->

<!-- 2. **Ask at least three scientific questions.** -->
<!-- + These should drive your data analyses. -->
<!-- + Requires approval from Dr. Busta. -->

<!-- 3. **Analyze your data using what you learned in class.** -->
<!-- + Refer to our book. -->
<!-- + Ask Dr. Busta for assistance. -->

<!-- 4. **Create a written overview of your analysis**. A mini-manuscript in R Markdown: -->
<!-- + *Content* similar to the articles we looked at in class, though shorter. -->
<!-- + *Layout* similar to this example ([pdf](https://github.com/thebustalab/thebustalab.github.io/blob/master/integrated_bioanalytics/final_project/final_project_example.pdf), [rmd](https://github.com/thebustalab/thebustalab.github.io/blob/master/integrated_bioanalytics/final_project/final_project_example.Rmd)). -->

<!-- ## scope {-} -->

<!-- When conducting a project of this type, it is very common for there to be mismatches in the scope of how the project was conducted and how the written report is presented (see image below). We often spend LOTS of time exploring our data and running into dead ends, conclusions that are mundane, or questions we can't answer. When we write a report on the project, we often focus the report of a specific discovery we made during our vast avenues of exploration, rather than boring the reader with all the mundane details. -->

<!-- ```{r fig.align='center', echo=FALSE, include=identical(knitr:::pandoc_to(), 'html'), results="markup"} -->
<!-- knitr:::include_graphics('https://thebustalab.github.io/integrated_bioanalytics/images/scope.jpeg', dpi = NA) -->
<!-- ``` -->

<!-- ## order and content {-} -->

<!-- The manuscript will be comprised of a title, abstract, introduction, results and discussion section, figures and captions, conclusions section, and at least five references. Please note the following when preparing your manuscript: the orders of presentation and preparation do not have to be the same (see the images below)! While in some instances a scientist may choose to write the components of a manuscript in the same order in which they appear on the page, this is not always the case. The order of preparation suggsted above is designed to minimize the amount of revision / re-writing that needs to be performed during the manuscript preparation process. Note that the suggested order of composition is in line with the class schedule for the rest of the semester. -->

<!-- ```{r fig.align='center', echo=FALSE, include=identical(knitr:::pandoc_to(), 'html'), results="markup"} -->
<!-- knitr:::include_graphics('https://thebustalab.github.io/integrated_bioanalytics/images/writing_order2.png', dpi = NA) -->
<!-- ``` -->

<!-- Here is a guide for documenting analysis in a format that is polished and comprehensible. Note that each section is written for a specific and slightly unique audience. Utilizing R Markdown, the document created will convey findings and narrate the research process. In crafting your R Markdown document, ensure that code remains concealed in the final presentation by including echo = FALSE within chunk headers. This action hides the R code blocks in the output, yet permits their execution for generating figures and results. -->

<!-- TITLE: Craft a title that’s both clear and descriptive. It should be accessible to specialists in the field as well as the wider scientific audience, avoiding overly technical language that might limit its broader appeal. -->

<!-- ABSTRACT: Summarize the study in the abstract, providing detail that will be informative to experts and also comprehensible to those outside the field. It should briefly outline the study’s aims, methods, key results, and conclusions, offering a snapshot of the entire project. -->

<!-- INTRODUCTION: In the introduction, present the context and significance of the research in a way that's understandable to researchers and those not as versed in the subject. Clearly enumerate the multiple research questions that the you aim to answer, highlighting the research's relevance and framing the inquiry. -->

<!-- METHODS: Describe where the dataset was sourced, any data processing steps taken, and provide a detailed description of the analysis procedures utilized in RStudio. This section should be detailed enough to allow for replication and validation, yet clearly written to be accessible to non-experts. The explanation of the methods should help readers understand how the research questions were addressed. -->

<!-- RESULTS AND DISCUSSION WITH FIGURES AND CAPTIONS: Integrate your findings with clear, illustrative figures and captions within this section, ensuring they can be understood independently of the text for visual learners. The written portion should concisely interpret the results in light of the research questions, discussing the significance of the findings in a way that appeals to both those interested in the analytical nuances and those seeking to understand the overall implications. -->

<!-- CONCLUSION: Summarize the primary insights and their relevance, keeping this section succinct and to the point. It should crystallize the main findings and their contribution to the field, suited for readers who seek a quick synopsis without delving into the full text. -->

<!-- REFERENCES: Include at least five references to substantiate your research, ensuring they are pertinent and formatted to facilitate easy follow-up for interested readers. The references should be organized to serve both as a trail for fellow researchers and a resource for those who are less experienced in the academic discourse. -->

<!-- ## scientific questions {-} -->

<!-- Scientific questions are pivotal in plant chemistry research, especially when examining the quantification of compounds in various plants, tissues, or environments. They orient the scope of inquiry and dictate the choice of analytical methods to draw pertinent conclusions from data. -->

<!-- DESCRIPTIVE questions might catalog the variety or concentration of phytochemicals present in a given species, often employing summary statistics to encapsulate the data: -->

<!-- - What is the average concentration of alkaloids found in the leaves of nightshade plants in temperate zones? -->

<!-- - How do the levels of flavonoids vary among different tissues of the grapevine? -->

<!-- - What is the frequency distribution of terpene profiles in pine populations across different altitudes? -->

<!-- CORRELATIVE questions investigate the relationships between environmental factors and chemical expression in plants, typically utilizing regression modeling: -->

<!-- - Does the level of UV radiation correlate with the production of protective anthocyanins in vineyard grape varieties? -->

<!-- - How is the accumulation of heavy metals in fern tissues related to soil pollution levels? -->

<!-- COMPARATIVE questions explore variations or consistencies across groups or conditions, often answered through statistical comparisons or pattern recognition methods like clustering: -->

<!-- - Which are more similar in their secondary metabolite profiles, medicinal herbs grown in greenhouse conditions or in the wild? -->

<!-- - What distinguishes the phenolic compound content in shade-grown coffee plants versus those grown in direct sunlight? -->

<!-- - Is there a significant difference in essential oil compositions between lavender plants cultivated in different soil types? -->

<!-- Unclear: How should social networking sites address the harm they cause?
Clear: What action should social networking sites like MySpace and Facebook take to protect users’ personal information and privacy?

The unclear version of this question doesn’t specify which social networking sites or suggest what kind of harm the sites might be causing. It also assumes that this “harm” is proven and/or accepted. The clearer version specifies sites (MySpace and Facebook), the type of potential harm (privacy issues), and who may be experiencing that harm (users). A strong research question should never leave room for ambiguity or interpretation.

Unfocused: What is the effect on the environment from global warming?
Focused: What is the most significant effect of glacial melting on the lives of penguins in Antarctica?

The unfocused research question is so broad that it couldn’t be adequately answered in a book-length piece, let alone a standard college-level paper. The focused version narrows down to a specific effect of global warming (glacial melting), a specific place (Antarctica), and a specific animal that is affected (penguins). It also requires the writer to take a stance on which effect has the greatest impact on the affected animal. When in doubt, make a research question as narrow and focused as possible.

Too simple: How are doctors addressing diabetes in the U.S.?
Appropriately Complex:  What main environmental, behavioral, and genetic factors predict whether Americans will develop diabetes, and how can these commonalities be used to aid the medical community in prevention of the disease? -->


# figures & captions {-}

## {-}

## figures {-}

One of the first components in preparing a scientific manuscript is creating high quality figures. Considering the following for your figures:

- General Appearance:

Create plots that are clean, professional, and easy to view from a distance. Ensure axes tick labels are clear, non-overlapping, and utilize the available space efficiently for enhanced readability and precision. Use an appealing (and color blind-friendly) color palette to differentiate data points or categories. Tailor axes labels to be descriptive, and select an appropriate theme that complements the data and maintains professionalism.

- Representing Data:

Appropriate Geoms and Annotations: Choose geoms that best represent the data and help the viewer evaluate the hypothesis or make the desired comparison. Include raw data points where possible for detailed data distribution understanding. Consider apply statistical transformations like smoothing lines or histograms where appropriate to provide deeper insights into the data. Consider using facets for visualizing multiple categories or groups, allowing for easier comparison while maintaining a consistent scale and layout. Adhere to specific standards or conventions relevant to your field, including the representation of data, error bars, or statistical significance markers.

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/plot_quality.jpg" alt="" width="100%" style="display: block; margin: auto;" />

### insets {-}

Zoom in on certain plot regions


``` r
library(ggpp)
p <- ggplot(mpg, aes(displ, hwy, colour = factor(cyl))) +
  geom_point() 

data.tb <- 
  tibble(x = 7, y = 44, 
         plot = list(p + 
                       coord_cartesian(xlim = c(4.9, 6.2), 
                                       ylim = c(13, 21)) +
                       labs(x = NULL, y = NULL) +
                       theme_bw(8) +
                       scale_colour_discrete(guide = "none")))

ggplot(mpg, aes(displ, hwy, colour = factor(cyl))) +
  geom_plot(data = data.tb, aes(x, y, label = plot)) +
  annotate(geom = "rect", 
           xmin = 4.9, xmax = 6.2, ymin = 13, ymax = 21,
           linetype = "dotted", fill = NA, colour = "black") +
  geom_point() 
```

<img src="index_files/figure-html/unnamed-chunk-23-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Plot insets


``` r
p <- ggplot(mpg, aes(factor(cyl), hwy, fill = factor(cyl))) +
  stat_summary(geom = "col", fun = mean, width = 2/3) +
  labs(x = "Number of cylinders", y = NULL, title = "Means") +
  scale_fill_discrete(guide = "none")

data.tb <- tibble(x = 7, y = 44, 
                  plot = list(p +
                                theme_bw(8)))

ggplot(mpg, aes(displ, hwy, colour = factor(cyl))) +
  geom_plot(data = data.tb, aes(x, y, label = plot)) +
  geom_point() +
  labs(x = "Engine displacement (l)", y = "Fuel use efficiency (MPG)",
       colour = "Engine cylinders\n(number)") +
  theme_bw()
```

<img src="index_files/figure-html/unnamed-chunk-24-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Image insets


``` r
Isoquercitin_synthase <- magick::image_read("https://thebustalab.github.io/integrated_bioanalytics/images/homology2.png")
grobs.tb <- tibble(x = c(0, 10, 20, 40), y = c(4, 5, 6, 9),
                   width = c(0.05, 0.05, 0.01, 1),
                   height =  c(0.05, 0.05, 0.01, 0.3),
                   grob = list(grid::circleGrob(), 
                               grid::rectGrob(), 
                               grid::textGrob("I am a Grob"),
                               grid::rasterGrob(image = Isoquercitin_synthase)))

ggplot() +
  geom_grob(data = grobs.tb, 
            aes(x, y, label = grob, vp.width = width, vp.height = height),
            hjust = 0.7, vjust = 0.55) +
  scale_y_continuous(expand = expansion(mult = 0.3, add = 0)) +
  scale_x_continuous(expand = expansion(mult = 0.2, add = 0)) +
  theme_bw(12)
```

<img src="index_files/figure-html/unnamed-chunk-25-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### paneled figures {-}

Many high quality figures are paneled figures in which there is more than one panel. Here is a simple way to make such figures in R. First, make each component of the paneled figure and send the plot to a new object:


``` r
color_palette <- RColorBrewer::brewer.pal(11, "Paired")
names(color_palette) <- unique(alaska_lake_data$element)

plot1 <- ggplot(
  data = filter(alaska_lake_data, element_type == "bound"),
  aes(y = lake, x = mg_per_L)
) +
  geom_col(
    aes(fill = element), size = 0.5, position = "dodge",
    color = "black"
  ) +
  facet_grid(park~., scales = "free", space = "free") +
  theme_bw() + 
  scale_fill_manual(values = color_palette) +
  scale_y_discrete(name = "Lake Name") +
  scale_x_continuous(name = "Abundance mg/L)") +
  theme(
    text = element_text(size = 14)
  )

plot2 <- ggplot(
  data = filter(alaska_lake_data, element_type == "free"),
  aes(y = lake, x = mg_per_L)
) +
  geom_col(
    aes(fill = element), size = 0.5, position = "dodge",
    color = "black"
  ) +
  facet_grid(park~., scales = "free", space = "free") +
  theme_bw() + 
  scale_fill_manual(values = color_palette) +
  scale_y_discrete(name = "Lake Name") +
  scale_x_continuous(name = "Abundance mg/L)") +
  theme(
    text = element_text(size = 14)
  )
```

Now, add them together to lay them out. Let's look at various ways to lay this out:


``` r
library(cowplot)
plot_grid(plot1, plot2)
```

<img src="index_files/figure-html/unnamed-chunk-27-1.png" alt="" width="100%" style="display: block; margin: auto;" />


``` r
plot_grid(plot1, plot2, ncol = 1)
```

<img src="index_files/figure-html/unnamed-chunk-28-1.png" alt="" width="100%" style="display: block; margin: auto;" />


``` r
plot_grid(plot_grid(plot1,plot2), plot1, ncol = 1)
```

<img src="index_files/figure-html/unnamed-chunk-29-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### exporting graphics {-}

To export graphics from R, consider the code below. The <path_to_file_you_want_to_create> should be something like: "C:\\Desktop\\the_file.png" (i.e. a path to a specific file with a .png suffix. It should be a file that does not yet exist - if it does already exist, it will be overwritten. You should adjust with height and width to get the image to look how you want, then once you have that dialed in, crank the resolution to 1200 or 2400 and export a final version.


``` r
plot <- ggplot(data, aes(x = x, y = y)) + geom_point()

png(filename = <path_to_file_you_want_to_create>, width = 8, height = 8, res = 600, units = "in")

plot

dev.off()
```


``` r
plot <- ggplot(data, aes(x = x, y = y)) + geom_point()

pdf(file = <path_to_file_you_want_to_create>, width = 8, height = 8)

plot

dev.off()
```

## captions {-}

Figures are critical tools for clearly and effectively communicating scientific results. However, as Reviewer 2 will tell you, a figure is only as good as its caption. Captions provide essential context, guiding the reader through the significance, structure, and details of the visual information presented. Below are some guidelines to help you craft informative captions. The recommendations are organized into categories, covering essential components like figure titles, panel descriptions, variable definitions, data representation details, statistical analyses, and data sources. Some example captions and a helpful interactive tool (`buildCaption()`) are also included to streamline caption construction and ensure consistency in your scientific communication.

### title and text {-}

- **Figure Title:**  
- Provide a concise, descriptive title that summarizes the overall message or purpose of the figure.
- Ensure the title quickly informs the reader about the main topic, experimental system, or hypothesis addressed by the figure.

- **In All Caption Text:**
- Avoid using unexplained abbreviations or jargon. If abbreviations are necessary, provide definitions at first use.

### panel-by-panel descriptions {-}

- **Panel Identification:**  
  - Label each panel (e.g., A, B, C, etc.) and refer to these labels consistently in the caption.

- **Graph Type and Layout:**  
  - State the type of plot (line plot, bar chart, scatter plot, histogram, etc.). When in doubt, "plot" is okay.
  - Describe any special features such as insets, overlays, or embedded plots (e.g., zoomed regions, additional mini-panels).

- **Axes and Variables:**  
  - Clearly define what is on each axis (x vs. y) in descriptive terms, including units of measurement (e.g., time in seconds, concentration in µM).
  - Explain if additional dimensions (such as color coding, marker sizes, or symbols) are used to represent extra variables.

- **Data Representation Details:**
  - Describe what the individual data points, bars, or error bars represent. For example:
    - **Data Points/Bars:** Explain whether they indicate individual measurements, means, medians, or other summary statistics.
    - **Error Bars:** Specify whether these indicate standard error, standard deviation, 95% confidence intervals, or another metric.
  - Note any graphical elements like trend lines or regression lines and what model or fit has been applied.

- **Sample Size and Replicates:**  
  - Indicate the number of independent samples or experimental replicates underlying each element of the graph.

- **Statistical Analysis and Comparisons:**
  - Describe any control experiments or baseline data presented in the figure, including how they were used to validate or compare with experimental results.
  - State any statistical tests used (e.g., t-test, ANOVA, regression analysis) and the significance level(s).
  - Describe how statistical significance is indicated in the figure (e.g., asterisks, brackets, p-value annotations).
  - Provide any necessary details about data normalization, transformation, or curve fitting that influence data interpretation.
  - For figures with scale bars or reference markers (e.g., microscopy images), specify the scale explicitly.
  
### data source and methodology {-}

- **Data Origins and Methodology:**  
  - Clearly state where the data come from (e.g., experimental assays, clinical samples, simulations, or databases).
  - If the data are derived from previously published work or a public repository, include proper references or accession numbers, if reasonable / possible.
  - Consider including a summary of the methods used to obtain or generate the data. This is standard practice in some fields - have a look at what articles from your field typically include.
  - Consider including information on experimental conditions (e.g., treatment concentrations, temperature, environmental conditions) or computational parameters (e.g., algorithm settings), assuming these weren't already mentioned when describing the axes.
  - Mention any image processing steps (e.g., brightness/contrast adjustments, background subtraction) if these steps are critical for understanding the visual data.

### example captions {-}

<div class="figure" style="text-align: center">
<img src="index_files/figure-html/unnamed-chunk-32-1.png" alt="Figure 1: Carbon, nitrogen, and phosphorous in Alaskan lakes. A) A bar chart showing the abundance (in mg per L, x-axis) of the bound elements (C, N, and P) in various Alaskan lakes (lake names on y-axis) that are located in one of three parks in Alaska (park names on right y groupings). B) A bar chart showing the abundance (in mg per L, x-axis) of the free elements (Cl, S, F, Br, Na, K, Ca, and Mg) in various Alaskan lakes (lake names on y-axis) that are located in one of three parks in Alaska (park names on right y groupings). The data are from a public chemistry data repository. Each bar represents the result of a single measurement of a single analyte, the identity of which is coded using color as shown in the color legend. Abbreviations: BELA - Bering Land Bridge National Preserve, GAAR - Gates Of The Arctic National Park &amp; Preserve, NOAT - Noatak National Preserve." width="100%" />
<p class="caption">(\#fig:unnamed-chunk-32)Figure 1: Carbon, nitrogen, and phosphorous in Alaskan lakes. A) A bar chart showing the abundance (in mg per L, x-axis) of the bound elements (C, N, and P) in various Alaskan lakes (lake names on y-axis) that are located in one of three parks in Alaska (park names on right y groupings). B) A bar chart showing the abundance (in mg per L, x-axis) of the free elements (Cl, S, F, Br, Na, K, Ca, and Mg) in various Alaskan lakes (lake names on y-axis) that are located in one of three parks in Alaska (park names on right y groupings). The data are from a public chemistry data repository. Each bar represents the result of a single measurement of a single analyte, the identity of which is coded using color as shown in the color legend. Abbreviations: BELA - Bering Land Bridge National Preserve, GAAR - Gates Of The Arctic National Park & Preserve, NOAT - Noatak National Preserve.</p>
</div>

### buildCaption {-}

To help you manage the suggestions above, please consider using the `buildCaption()` tool, which you can open using the command below. That command should open an interactive window with a checklist to help you quickly build quality captions.


``` r
buildCaption()
```

The same command works in the <a href="/integrated_bioanalytics/sandbox.html" target="_blank" rel="noopener">general purpose sandbox</a>, where the checklist opens below the editor and the figure it refers to is simply the plot you just drew. A good way to work is to build the caption into the figure itself as you go:


``` r
ggplot(alaska_lake_data, aes(x = water_temp, y = lake)) +
  geom_point() +
  labs(caption = str_wrap("Figure 1: Water temperature in Alaskan lakes. ...", width = 110))
```

Note the `str_wrap()`: `ggplot` draws a caption as a single line and clips it at the edge of the plot, so a caption of any real length needs to be broken across lines before it will fit. Adjust `width` to taste.

## {-}

## further reading {-}

- [Grammar extensions and insets with `ggpp`](https://docs.r4photobiology.info/ggpp/articles/grammar-extensions.html#geom_plot)  
  This article explains how to use the `ggpp` extension to add insets and annotations to `ggplot2` graphics in R. It introduces grammar extensions that allow you to insert subplots, highlight specific regions, and incorporate custom graphical elements in a composable and expressive way. Particularly useful for emphasizing detail or providing context within complex figures.

- [Patchwork: Simple plot layout with ggplot2](https://patchwork.data-imaginist.com/index.html)  
  `Patchwork` is an elegant and intuitive package for arranging multiple `ggplot2` plots into a single composite figure. With a minimal syntax that mirrors mathematical layout expressions, it allows users to combine plots vertically, horizontally, or in nested arrangements—ideal for creating figure panels for publications or presentations.

- [Cowplot: Versatile plot composition](https://wilkelab.org/cowplot/articles/plot_grid.html)  
  `Cowplot` is another popular package for composing multiple `ggplot2` plots. It offers more control and customization than `patchwork`, particularly for aligning plots, adjusting spacing, and embedding annotations. This makes it well-suited for fine-tuned figure design when preparing publication-quality graphics.


# question-driven report {-}

<!-- * Objective: Walk your reader through your results, drawing conclusions as you go. -->

<!-- * Tense: past tense and passive voice, because we are talking about what happened in the experiments, and reflecting with distance on the results.
 -->
<!-- * As you go: make notes of what should go into the introduction. -->

- A structured report with the following components:
  + Cover page: Title and author, Introductory paragraph
  + One section for each of three scientific question. Each section has one figure + caption, as well as one or more paragraphs explaining that figure and any conclusions that follow from it.
  + References

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/report_outline.jpg" alt="" width="100%" style="display: block; margin: auto;" />

## {-}

## brief structural example {-}

> **Chemical Pollutants in Minnesota Soils**\
>
>
>In order to better understand pollution in the state of Minnesota, this study focused on a detailed analyses of chemical measurements from soil samples from 300 sites around the state. The analyses consisted of a principal components analysis to determine which sites were similar to one another, thus answering the question of what sites exhibited similar pollutant profiles (Section 2.1). This first analysis was followed by statistical tests to see whether differences could be detected in the sites' chemistry, answering the question of whether there were any significant differences in the pollutant profiles at each site (Section 2.2).\
>
>
>*2.1 Principal Components Analysis*\
>
>
>To understand relationships between the sites from which soil chemistry was sampled, a principal components analysis was used. Each of the 20 different analytes, all of which contained halogen atoms, were included in the analysis. A scatter plot showing the position of each of the 300 samples in a space defined by dimesions 1 and 2 (which explain 54% and 35% of the total variance of the dataset, respectively), revealed that two major clusters are present, with a small number of outliers (Fig. 1). By color coding these two clusters according to whether the samples were collected from rural versus urban areas, it was possible to see that the first cluster was made out of almost exclusively samples from urban areas, while the second cluster was made up of almost entirely samples from rural areas. This suggested that variance in pollutant chemistry among the samples collected was assocaited with urban versus rural environments.\
>
>
>*2.2 Statistical Analyses*\
>
>
>Using the groupings that were identified via principal components analysis, statistical tests were conducted to determine if chemical abundances differed between groups. Tests for normality (Shapiro tests) revealed that the data could not be assessed using a parametric test but instead required the use of a non-parametric test. Accordingly, the Kruskall-Wallis test followed by post-hoc Dunn tests were applied, which showed that the abundances of halogenated pollutants is significantly higher in urban versus rural areas (p = 0.0035, Fig. 2A). These direct observations are consistent with conclusions drawn by others in recent literature reviews focused on hydrocarbon compounds (Petrucci et al., 2018; Hendrix et al., 2019). *Thus, the new chemical analyses presented here demonstrate that the discrepancy in urban versus rural pollution is true not only for hydrocarbon compounds (as had been found previously), but also for halogenated compounds.* Together, these findings strongly suggest that either cities are a source of more pollution or that there is some other mechanism that concentrates pollution in cities.\
>

## structure {-}

(key: **number of suggested sentences**: *purpose*: "example")

* Title and Author
  + **1** Use about 75-140 characters (ideally no more than 125 characters). There are essentially two types of titles: descriptive titles and mechanistic titles. 
    + If your manuscript is exploratory research, consider using a descriptive title. For example: "Comparative analysis of carbon, sulfur, and phosphorous chemistry in six Alaskan lakes."
    + If your manuscript is hypothesis-driven research, consider using a mechanistic title. For example: "Dissolved organic carbon in Alaskan lakes is heavily influenced by water pH and temperature."
    + A good title should:
      + Be indicative of the content of the paper
      + Attract the interest of potential readers
      + Reflect whether the article is descriptive or mechanistic
      + Include important keywords

* Introductory paragraph:
  + **1**: *State the aim of the report*: "The objective of this report is to..."
  + **3-4**: *Call out the subsections of the report according to methodology and scientific questions*: "We used method X to quantify property Y of our study subject and address the question "Does property Y vary based on the date the sample was collected?" (section 2.1)."

* Each subsection paragraph:
  <!-- + 1: *Statement of observation or lead-in*: "Based on the observation of X..." -->
  + **1**: *Purpose of the work described in this paragraph*: "In order to determine..."
  + **1**: *Review methods or experimental design specific to this subsection (if necessary)*
  + **4-5**: *Results of that method or experiment (i.e. data features)*
  + **1-2**: *Comparison of new results against those in literature (if possible)*
  + **1-2**: *Conclusion from the combined results or some other concluding remark* "Thus, our analysis revealed that..."

<!-- * Introductory paragraph: -->
<!--   + **1**: *Review the aim of the paper*: "In order to understand…" -->
<!--   + **3-4**: *Use a methods summary to call out subsections*: "We used method X to quantify property Y of our study subject (section 2.1)" -->

<!-- * Each subsection paragraph: -->
<!--   <!-- + 1: *Statement of observation or lead-in*: "Based on the observation of X..." -->
<!--   + **1**: *Purpose of the work described in this paragraph*: "In order to determine..." -->
<!--   + **1**: *Review methods or experimental design specific to this subsection (if necessary)* -->
<!--   + **4-5**: *Results of that method or experiment (i.e. data features)* -->
<!--   + **1-2**: *Comparison of new results against those in literature (if possible)* -->
<!--   + **1-2**: *Conclusion from the combined results or some other concluding remark* "Thus, analysis X revealed that..." -->
<!--   <!-- + **1**: *Interpretation of the conclusion in a larger context (if possible / reasonable)* -->

## suggestions {-}

Is there an efficient way to write in the format outlined above? Yes. Follow the step-by-step instructions below:

### outline then draft paragraphs {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/res_disc_1.jpg" alt="" width="100%" style="display: block; margin: auto;" />

1. **Identify "data features" -> "conclusion" combinations.** Using your figures, make a list of all the potentially interesting features in your data, then pair each feature with a possible conclusiona it could lead to. Example:
  + "The GC-MS data presented here indicates that cities have higher levels of pollution than rural areas (Fig. 1)," (a data feature)
  + "suggesting that either cities are a source of more pollution or that there is some other mechanism that concentrates pollution in cities." (a conclusion)
  
2. **Perform targeted literature searches.** Expand your "data feature" -> "conclusion" combinations with "supplementary information" or "literature information". Example:
  + "The GC-MS data presented here indicates that cities have higher levels of pollution than rural areas." (data feature)
  + "These direct observations are consistent with conclusions drawn by others in recent literature reviews (Petrucci., 2018; Hendrix et al., 2019)" (literature information)
  + "Overall, this suggests that either cities are a source of more pollution or that there is some other mechanism that concentrates pollution in cities." (conclusion)
  
3. **Group "data feature" -> "supp/lit info" -> "conclusion" combinations into paragraphs.** Edit each conclusion so that it highlights what new contribution your data makes to the situation. Also consider whether any of the parargaphs now suggest the existence of mechanisms. Example (note the conclusion sentence in italics that highlights the new findings):
  + "The GC-MS data presented here indicates that cities have higher levels of pollution than rural areas (Fig. 1). These direct observations are consistent with meta-analyses of previously published observations (Supplemental Figure 1), as well as with conclusions drawn by others in recent literature reviews (So and so et al., 2018; The other person et al., 2019). *The new chemical analyses presented here thus confirm this is true for hydrocarbon compounds, and extend the observation to halogenated compounds in the atmosphere.* Together these findings strongly suggest that either cities are a source of more pollution or that there is some other mechanism that concentrates pollution in cities.

### order then edit paragraphs {-}

1. **Identify paragraph characteristics and group**
  + Consider whether any of your paragraphs are prerequisites for others and whether any paragraphs can be grouped according to topic.
  + Group paragraphs according to topic and prerequisite dependencies (putting prereq dependencies as close to eachother as possible.)

2. **Rearrange paragraph groups** Create the most natural flow. Consider:
  + Starting with group of paragraphs most relevant to the overall pitch/goal of the paper
  + Ending on the group of paragraphs that has the most future perspective
  + Ending in a strong suit (i.e. not something too speculative)
  + Consider putting orphaned paragraphs (or a shortened version of them) into the conclusion section.

3. **Edit transitions between groups.** Edit each paragraph, particularly its first and last sentences, to connect the paragraphs into a flowing document. In particular:
  + There should be no implicit cross-paragraph references (i.e. a new paragraph should not begin "The compound described above exhibited other interesting properties", rather, "3-hydroxycinnamic acid exhibited other interesting properties.").
  + There should be no abrupt jumps in subject between paragraphs, if there are consider breaking the discussion into subsections to help the reader identify logical resting points.

## {-}

## further reading {-}

- [HHMI Educator Tips: Asking Scientific Questions](https://www.youtube.com/watch?v=8uZ9jUw6XN4). A short HHMI BioInteractive video on a method for developing scientific questions. Watch it before choosing the three questions your report will address, then use the method to draft questions that your dataset can actually answer and list the analyses each one would need.

<!-- ### other thoughts -->

<!-- * Somewhere in the discussion, be sure to list out what any unsolved problems you faced are. -->

<!-- end -->

<!-- start Conclusions -->

<!-- # conclusion and introduction {-} -->

<!-- * Objective (conclusion): to convey a short statement of the take-home messages of your study. What are the most important things that you want the reader to remember from your study? -->

<!-- * Objective (introduciton): to prepare the reader by giving the reader sufficient background to understand the study as a whole. It therefore should only contain information pertinent to understanding the study and its broader significance.  -->

<!-- * Make sure that the scope of your introduction is in-line with the scope of the conclusion. That way, the reader will not be underwhelmed, nor will your work be undersold. -->

<!-- ## structure {-} -->

<!-- **Conclusion:** -->

<!-- * *One paragraph* -->
<!--   <!-- first sentence of the conclusion should be a restatment of the goal -->
<!--   + **2-3**: Summarize over-arching conclusions from each section of the paper (omit the details described in results or discussion) -->
<!--   + **2-3**: Based on a general description of findings, use pros and cons to argue for, if possible, alternative hypotheses. -->
<!--   + **1-2**: Suggest experiments to test these hypotheses. -->
<!--   + **1-2**: Describe future directions. -->
<!-- <!-- * Integrate over-arching conclusions to discuss new avenues, i.e. integrating chain length specificity and secondary functional group installation to discuss how both might affect physical properties of wax mixtures, then how these might have evolved. -->

<!-- **Introduction:** -->

<!-- ```{r fig.align='center', echo=FALSE, include=identical(knitr:::pandoc_to(), 'html'), results="markup"} -->
<!-- knitr:::include_graphics('https://thebustalab.github.io/integrated_bioanalytics/images/knowledge_gaps.jpeg', dpi = NA) -->
<!-- ``` -->

<!-- * *Paragraph 1: Introduce the topic* -->
<!--   + **1**: Introduce a topic and, ideally, an application of the research you will describe. Grab reader's attention. -->
<!--   + **1**: State why the topic is important. -->
<!--   + **1**: Describe what is known about the topic (at least, as pertains to the work at hand). -->
<!--   + **1**: Identify a gap in knowledge: "despite research in this area, here is what we don't know about the topic." -->
<!--   + **1**: List the negative things that will happen if we don't fill this gap in knowledge. -->

<!-- * *Paragraph 2: Provide background information* -->
<!--   + **3-5**: Describe, in moderate detail, the background information (concepts, literature) relevant to the study. -->
<!--   + **1**: End by saying how the details you just described relate to the application/topic described in the first paragraph. -->

<!-- * *Paragraph 3: Objectives of this study* -->
<!--   + **1**: State the objective of this study. -->
<!--   + **1**: Briefly describe what was done and the techniques or instruments used. -->
<!--   + **1-2**: For this project, briefly describe where you got the data, how you cleaned it up, if you merged multiple datasets, etc. -->
<!--   + **1**: (optional) State the major conclusion from the work and what it means for the application described in paragraph 1. -->

<!-- ## suggestions {-} -->

<!--   + If something is well-established, say so. -->
<!--   + Be clear about what is speculation. -->
<!--   + Last paragraph can mention objectives in list form. -->
<!--   + Last sentence can briefly mention methods (specific techniques or instruments) that were used. -->

<!-- end -->

<!-- start Abstract -->

<!-- # abstract and title {-} -->

<!-- ## abstract -->

<!-- ```{r fig.align='center', echo=FALSE, include=identical(knitr:::pandoc_to(), 'html'), results="markup"} -->
<!-- knitr:::include_graphics('https://thebustalab.github.io/integrated_bioanalytics/images/abstract_guide.jpeg', dpi = NA) -->
<!-- ``` -->

<!-- * **Structure** *One paragraph* Use about 200 - 500 words (ideally no more than 400 words) -->
<!--   + **1-2 sentences**: Introduction: Describe the topic, the motivation, and overall purpose of the research (Why is this research interesting and important? What gap in our knowledge does it fill?) -->
<!--   + **1-2 sentences**: Objective: Specific research objective, and potentially hypotheses/predictions, if any. -->
<!--   + **1-2 sentences**: Methods: Very concise overview of the methods used to address the research questions. -->
<!--   + **2-3 sentences**: Results/Discussion: Describe the major results (what you found) and interpretation of the results (what the results mean). -->
<!--   + **1-2 sentences**: Conclusions: Synthesizes the major contributions of the study into the context of the larger field to which the study belongs. What did we learn about the bigger picture of this field in general from doing this study? -->

<!-- * **Function: an abstract proves a short summary of the entire study.** The abstract should include the motivation or reason for conducting the study, what the research question or hypothesis was, how the experiments were conducted, what the results were, how the results are interpreted in light of the research question or hypothesis, and a concluding sentence about the general contribution or importance of the study. A good abstract should: -->
<!--   + Inform readers about the article’s content -->
<!--   + Summarize complex information in a clear, concise manner -->
<!--   + Help readers decide whether or not to read the article -->
<!--   + Used in conferences to summarize what the speaker will say during his/her presentation -->

<!-- ### other thoughts -->

<!-- * Whatever you identify as the strongest sentences in the main text, make sure those are reflected in the abstract -->

<!-- ## further reading {-} -->

<!-- * [Titles Guide](https://libguides.usc.edu/writingguide/title) -->

<!-- * [Abstract Guide] (https://www.cbs.umn.edu/sites/default/files/public/downloads/Annotated_Nature_abstract.pdf) -->

<!-- end -->
________________________________________________________________________________________________
________________________________________________________________________________________________
________________________________________________________________________________________________

# (PART) APPENDIX {-}


# installation {-}

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/installation.png" alt="" width="100%" style="display: block; margin: auto;" />

## R {-}

R is the computing language we will use to run our analyses and produce high quality plots. If you already have R installed (you will need at least version 4.5), you can go straight to installing RStudio. If not, follow these steps to install R:

1. Go to https://cran.r-project.org/

2. Click on "Download R for \<your operating system\>" (see footnote), depending on your operating system you will select "Download R for Linux", "Download R for (Mac) OS X", or "Download R for Windows".

We will use \<this notation\> quite a bit. It indicates a place where you should insert information, data, or something similar that corresponds to your particular situation. In this example it means insert "your operating system", i.e. Linux, (Mac) OS X, or Windows.

3. For Mac: download the .pkg file for the latest release. For PC: click "install R for the first time", then click "Download R \<version\> for Windows".

4. After the executable finishes downloading (in Windows, it is a file with .exe extension; for Mac, it is a .dmg file or a .dmg inside a .pkg file), open the file as an administrator, and follow the installation instructions. R should install without any problems. You can click OK for all of the windows that pop-up during installation, and choose a "regular" installation (if given the choice). 

If you have trouble installing R please google "Install R Mac" or "Install R PC" and follow one the many video tutorials out there. If you have tried this and are still having trouble, please contact me.

### checking your R version {-}

If R is already on your computer, check its version before going any further. The course package is built for R 4.5 and newer, and on an older R the installation will try to build it from scratch and usually fail. Open R or RStudio and type this into the console:


``` r
R.version.string
```

R answers with a line such as `"R version 4.5.1 (2025-06-13)"`. If the number after "R version" is 4.5 or higher, you are ready for RStudio. If it is lower, update R by installing the newest version over the top of the old one: close RStudio, then follow steps 1 to 4 above. On a Mac the new version replaces the old one. On Windows it is installed alongside, and RStudio uses the newest version automatically. Windows users can instead update from inside R: open the plain R program (not RStudio) and run `install.packages("installr")` and then `installr::updateR()`.

Each version of R keeps its own set of packages, so after updating R you need to install the course packages again (see the phylochemistry section below). Run `R.version.string` once more to confirm the update worked.

## RStudio {-}

Once we install R, we can install RStudio, which is essentially a convenient way of interacting with R. Some people do not like RStudio and prefer to interact with R directly. This is fine, but many beginning R users find RStudio helpful, so I recommend it. Follow these steps to install RStudio:

1. Go to https://rstudio.com/

2. Click "DOWNLOAD" at the top of the page.

3. Click the "DOWNLOAD" button that corresponds to RStudio Desktop with the free Open Source License.

4. The page may automatically detect which operating system you are using and recommend a version for you. If it does, download that file (.exe for PC or .dmg for Mac). If not, scroll down to the "All Installers" section and download the file that is right for you. Open the file as an administrator, and follow the installation instructions. RStudio should install without any problems. You can click OK for all of the windows that pop-up during installation, and choose a "regular" installation (if given the choice).

If you have trouble installing RStudio please google "Install RStudio Mac" or "Install RStudio PC" and following one the many video tutorials out there. If you have tried this and are still having trouble, please contact me.

## verification {-}

Open RStudio by clicking on the appropriate file in your applications folder, or wherever it is saved on your computer. You will see several windows. One is the Code Editor, one is the R Console, one is the Workspace and History, and one is the Plots and Files window.

<img src="https://thebustalab.github.io/integrated_bioanalytics/images/rstudio_components.png" alt="" width="100%" style="display: block; margin: auto;" />

The R Console window should have a `>` in it. Type `head(Indometh)`. This should display the first six lines of a data set describing the pharmacokinets of indomethacin. This is one of the built in datasets in R - you do not need any additional files to run this test.


``` r
head(Indometh)
## Grouped Data: conc ~ time | Subject
##   Subject time conc
## 1       1 0.25 1.50
## 2       1 0.50 0.94
## 3       1 0.75 0.78
## 4       1 1.00 0.48
## 5       1 1.25 0.37
## 6       1 2.00 0.19
```

Next, type `plot(Indometh)` into the R Console. This will plot the indomethacin dataset in a basic way.


``` r
plot(Indometh)
```

<img src="index_files/figure-html/unnamed-chunk-818-1.png" alt="" width="100%" style="display: block; margin: auto;" />

If both the above commands (`head(Indometh)` and `plot(Indometh)`) worked and there were no error messages during installation, then you should be ready to proceed.

<!-- ## tidyverse

For us to run our analyses, we need to install a set of add-on functions that expand R's capabilities. These functions are collected in something called the tidyverse, a very well-known and widely-used R package. You do not need to manually download anything to complete this installation - R will do it for you. In the R Console, type `install.packages("tidyverse", repos = "https://cran.us.r-project.org")` to install the tidyverse. Let's try it:

RSudio might ask you: "Do you want to install from sources the packages which need compilation? (Yes/no/cancel)", for now, type `no` and press enter.


``` r
install.packages("tidyverse", repos = "https://cran.us.r-project.org")
```

Let's make sure your version of the tidyverse is installed correctly. To do this, we will load the `tidyverse` library/package inside of an R session. We can do this using `library(tidyverse)`. Let's try it:

``` r
library(tidyverse)
```

If the library load correctly - then you are set to go! If not, try updating your R / RStudio installations, the re installing the tidyverse. If this still fails, please contact me. -->

## TeX {-}

In this class we will generate high quality reports suitable for submission to supervisors, academic journals, etc. For this, we need the typesetting engine TeX. There are a few ways to do this. The easiest way is using the following commands:


``` r
install.packages(c('tinytex', 'rmarkdown'))
```

If you are on Mac, you may get an error about "not being able to write to a path" or something like that. In that case you probably need to open your terminal and run the following two commands: 

```
sudo chown -R \`whoami\`:admin /usr/local/bin
```

  and then 

```
~/Library/TinyTeX/bin/\*/tlmgr path add
```

Then, on both Mac and PC, you then need to do:

``` r
tinytex::install_tinytex()
```

Other options are: if you have Windows, download and install [MikTeX](https://miktex.org/download). If you have OSX, you can download and install [MacTeX](https://www.tug.org/mactex/morepackages.html).

## phylochemistry {-}

In addition to the tidyverse, there are a variety of other packages we will need, as well as some datasets and custom functions. The datasets and custom functions come in the course's R package, phylochemistry, which also installs the other packages the chapters use. Install everything by running these two commands once in the R console:


``` r
install.packages("BiocManager")
install.packages(c("tidyverse", "phylochemistry"), repos = c("https://thebustalab.r-universe.dev", BiocManager::repositories()))
```

The first command installs BiocManager, a small helper that points R at the version of Bioconductor that matches your version of R. Bioconductor hosts a few of the packages phylochemistry relies on, such as the tree-drawing package ggtree. The second command installs the tidyverse and phylochemistry along with everything they need. The installation can take several minutes. If R asks "Do you want to install from sources the packages which need compilation?", type `no` and press enter. You only need to do this once on each computer, and again after you upgrade R.

Then, each time you open R or RStudio, load the tidyverse and phylochemistry:


``` r
library(tidyverse)
library(phylochemistry)
```

The datasets used in this book, such as `algae_data`, are available as soon as phylochemistry is loaded. A few large datasets are downloaded the first time you ask for them, for example `ny_trees <- getDataset("ny_trees")`. Some functions in the later chapters need extra packages, and the first time you use one of them it will tell you what to install.

If you are in the Busta Lab, also install the lab package once, then load it in each session alongside phylochemistry:

```r
install.packages("bustalab", repos = c("https://thebustalab.r-universe.dev", BiocManager::repositories()))
library(bustalab)
```

### keeping phylochemistry up to date {-}

The course package gets new functions and fixes during the semester. When a newer version is available, loading it prints a short message such as:

```
A newer version is available: phylochemistry 1.0.4 (you have 1.0.3). To update, run: updatePhylochemistry()
```

When you see it, type the command it names:


``` r
updatePhylochemistry()
```

This installs the newest phylochemistry, along with bustalab if you have it. Then restart R (in RStudio: Session > Restart R) and run `library(phylochemistry)` again, since a package that is already loaded cannot be swapped for the new one. R checks for updates at most once a day and stays silent when you are offline. If the update fails on Windows, restart R and run `phylochemistry::updatePhylochemistry()` before loading the package.

If you installed phylochemistry before this message existed (any version before 1.0.1), or if you used the older `source("https://thebustalab.github.io/phylochemistry/phylochemistry.R")` line, your copy will never show the message. Update it once by running the `install.packages(c("tidyverse", "phylochemistry"), ...)` line above again: that line always installs the newest version. You can check which version you have with `packageVersion("phylochemistry")`.

<!-- end -->

## data import {-}

Once R, RStudio, and phylochemistry are installed, the last piece is getting your own data into R. The sandboxes in this book load their datasets for you, but data sitting on your own hard drive has to be imported, and there are two ways to do it.

The easiest way to do this is to use the interactive command `readCSV()`, a function that comes with phylochemistry. You run `readCSV()` in your console, then navigate to the data on your hard drive.

Another option is to read the data in from a path. For this, you will need to know the "path" to your data file. This is essentially the street address of your data on your computer's hard drive. Paths look different on Mac and PC.

* On Mac: `/Users/lucasbusta/Documents/sample_data_set.csv` (note the forward slashes!)
* On PC: `C:\\My Computer\\Documents\\sample_data_set.csv` (note double backward slashes!)

You can quickly find paths to files via the following:

* On Mac: Locate the file in Finder. Right-click on the file, hold the Option key, then click "Copy <file> as Pathname"
* On PC: Locate the file in Windows Explorer. Hold down the Shift key then right-click on the file. Click "Copy As Path"

With these paths, we can read in data using the `read_csv` command. We'll run `read_csv("<path_to_your_data>")`. Note the use of QUOTES `""`! Those are necessary. Also make sure your path uses the appropriate direction of slashes for your operating system.


# specialized plots and maps {-}

Specialized plots use the concept of nonstandard coordinate systems to display data that standard plots represent poorly: three continuous variables in 3D scatter plots, overlaps among sets in Venn diagrams, three-part compositions in ternary plots, and geographic positions on maps. This analysis can be used to answer questions such as "Which items are shared among these sets?", "What are the relative proportions of the three components in each sample?", or "How do the measured values vary across these sampling locations?"

<hr>

This appendix collects plot types that are useful but specialized. None of them is part of the main
sequence of the book — each is a self-contained recipe you can come back to when your data happens to
have the shape it fits. Three of them (3D scatter, Venn, ternary) are unusual chart forms; the fourth,
mapping, is a larger topic in its own right.

*These sections were the tail of the former "data visualization III" chapter, which was dissolved on
2026-08-27: its network material became chapter 7, its distribution material moved into the
comparing-means chapter, and what remained is here.*

## specialized plots {-}


``` r
library(ggside)

i2 <- iris %>%
  mutate(Species2 = rep(c("A","B"), 75))
p <- ggplot(i2, aes(Sepal.Width, Sepal.Length, color = Species)) +
  geom_point()

p + geom_xsidedensity(aes(y=after_stat(density), xfill = Species), position = "stack")+
  geom_ysidedensity(aes(x=after_stat(density), yfill = Species2), position = "stack") +
  theme_bw() + 
  facet_grid(Species~Species2, space = "free", scales = "free") +
  labs(title = "FacetGrid", subtitle = "Collapsing All Side Panels") +
  ggside(collapse = "all") +
  scale_xfill_manual(values = c("darkred","darkgreen","darkblue")) +
  scale_yfill_manual(values = c("black","gold"))
```

<img src="index_files/figure-html/unnamed-chunk-840-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### 3D scatter plots {-}

`phylochemistry` contains a function to help you make somewhat decent 3D scatter plots. Let's look at an example (see below). For this, we use the function `points3D`. We give it a `data` argument that gives it vectors of data that should be on the x, y, and z axes, along with a vector that uniquely identifies each observation. We also tell it the angle of the z axis that we want, the integer to which ticks should be rounded, and the tick intervals. The function returns data that we can pass to ggplot to make a 3D plot.


``` r
pivot_wider(hawaii_aquifers, names_from = "analyte", values_from = "abundance") %>%
  mutate(sample_unique_ID = paste0(aquifer_code, "_", well_name)) -> aquifers

output <- points3D(
  data = data.frame(
    x = aquifers$SiO2,
    y = aquifers$Cl,
    z = aquifers$Mg,
    sample_unique_ID = aquifers$sample_unique_ID
  ),
  angle = pi/2.4,
  tick_round = 10,
  x_tick_interval = 10,
  y_tick_interval = 20,
  z_tick_interval = 20
)

str(output)
## List of 6
##  $ grid          :'data.frame':	14 obs. of  4 variables:
##   ..$ y   : num [1:14] 0 0 0 0 0 ...
##   ..$ yend: num [1:14] 96.6 96.6 96.6 96.6 96.6 ...
##   ..$ x   : num [1:14] 10 20 30 40 50 ...
##   ..$ xend: num [1:14] 35.9 45.9 55.9 65.9 75.9 ...
##  $ ticks         :'data.frame':	37 obs. of  4 variables:
##   ..$ y   : num [1:37] 0 0 0 0 0 0 0 0 0 0 ...
##   ..$ yend: num [1:37] 1.93 1.93 1.93 1.93 1.93 ...
##   ..$ x   : num [1:37] 10 20 30 40 50 60 70 80 10 20 ...
##   ..$ xend: num [1:37] 10.5 20.5 30.5 40.5 50.5 ...
##  $ labels        :'data.frame':	29 obs. of  3 variables:
##   ..$ y    : num [1:29] -11.2 -11.2 -11.2 -11.2 -11.2 -11.2 -11.2 -11.2 0 20 ...
##   ..$ x    : num [1:29] 7.2 17.2 27.2 37.2 47.2 57.2 67.2 77.2 4.4 4.4 ...
##   ..$ label: num [1:29] 10 20 30 40 50 60 70 80 0 20 ...
##  $ axes          :'data.frame':	3 obs. of  4 variables:
##   ..$ x   : num [1:3] 10 10 80
##   ..$ xend: num [1:3] 80 10 106
##   ..$ y   : num [1:3] 0 0 0
##   ..$ yend: num [1:3] 0 280 96.6
##  $ point_segments:'data.frame':	106 obs. of  4 variables:
##   ..$ x   : num [1:106] 13 33.1 39.4 53.1 22.5 ...
##   ..$ xend: num [1:106] 13 33.1 39.4 53.1 22.5 ...
##   ..$ y   : num [1:106] 27.3 81.6 82.6 109.5 19.5 ...
##   ..$ yend: num [1:106] 7.34 11.59 12.56 15.45 5.51 ...
##  $ points        :'data.frame':	106 obs. of  3 variables:
##   ..$ x               : num [1:106] 13 33.1 39.4 53.1 22.5 ...
##   ..$ y               : num [1:106] 27.3 81.6 82.6 109.5 19.5 ...
##   ..$ sample_unique_ID: chr [1:106] "aquifer_1_Alewa_Heights_Spring" "aquifer_1_Beretania_High_Service" "aquifer_1_Beretania_Low_Service" "aquifer_1_Kuliouou_Well" ...
```

The output from points3D contains a grid, axes, and ticks, which should all be plotted using geom_segment. It also contains points that should be plotted with geom_point, and point segments that should be plotted with geom_segment. We can take the output from points3D and join it with the original data, which will occur according to our sample_unique_ID column. Then, we can also plot point metadata:


``` r
output$points <- left_join(output$points, aquifers)
## Joining with `by = join_by(sample_unique_ID)`
  
ggplot() +
  geom_segment(
    data = output$grid, aes(x = x, xend = xend, y = y, yend = yend),
    color = "grey80"
  ) +
  geom_segment(data = output$axes, aes(x = x, xend = xend, y = y, yend = yend)) +
  geom_segment(data = output$ticks, aes(x = x, xend = xend, y = y, yend = yend)) +
  geom_text(
    data = output$labels, aes(x = x, y = y, label = label),
    hjust = 0.5
  ) +
  geom_segment(
    data = output$point_segments,
    aes(x = x, xend = xend, y = y, yend = yend),
    linetype = "dotted", color = "black"
  ) +
  geom_point(
    data = output$points, aes(x = x, y = y, fill = aquifer_code),
    size = 3, shape = 21
  ) +
  theme_void() +
  scale_fill_manual(values = discrete_palette)
```

<img src="index_files/figure-html/unnamed-chunk-842-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### venn diagrams {-}


``` r
library(ggforce)
df <- data.frame(
  plant1 = sample(c(TRUE, FALSE), 24, replace = TRUE),
  plant2 = sample(c(TRUE, FALSE), 24, replace = TRUE),
  plant3 = sample(c(TRUE, FALSE), 24, replace = TRUE),
  attribute_name = sample(letters, 24, replace = FALSE)
)

vennAnalysis(df[,1:3]) %>%
  ggplot() +
    geom_circle(
      aes(x0 = x, y0 = y, r = r, fill = category),
      alpha = 0.4
    ) +
  scale_fill_brewer(palette = "Set1") +
  theme_void()
```

<img src="index_files/figure-html/unnamed-chunk-843-1.png" alt="" width="100%" style="display: block; margin: auto;" />


### ternary plots {-}

Ternary plots come from the `ggtern` package. Note that it is called with `ggtern::` in front of it
rather than being attached with `library(ggtern)`: attaching `ggtern` replaces several of `ggplot2`'s
own functions, including `ggplot()` itself, so every ordinary plot made afterwards in the same R
session goes through `ggtern` instead. Calling it with `ggtern::` gets the ternary plot without that
side effect.


``` r
alaska_lake_data %>%
  pivot_wider(names_from = "element", values_from = "mg_per_L") %>%
  ggtern::ggtern(aes(
    x = Ca,
    y = S,
    z = Na,
    color = park,
    size = pH
    )) +
  geom_point() 
```

<img src="index_files/figure-html/unnamed-chunk-844-1.png" alt="" width="100%" style="display: block; margin: auto;" />



## map data {-}

Geographic data is really its own subject, and what follows is an introduction rather than a treatment
of it. The point to take away is that a map is a plot like any other — the coordinates happen to be
longitude and latitude, and the one genuinely new idea is the **projection**, which is the decision
about how to flatten a curved surface onto a page. Every projection distorts something; choosing one is
a decision with consequences, not a default.

### plotting boundaries {-}

There is a simple way to plot maps with ggplot. The map data comes with `ggplot2`! Let's have a look. See below some of the data sets included. Options included with ggplot are: `world`, `world2`, `usa`, `state` (US), `county` (US), `nz`, `italy`, and `france`. `geom_polygon()` is useful for plotting these, at (at least to me) seems more intuitive than `geom_map()`.


``` r
head(map_data("world"))
##        long      lat group order region subregion
## 1 -69.89912 12.45200     1     1  Aruba      <NA>
## 2 -69.89571 12.42300     1     2  Aruba      <NA>
## 3 -69.94219 12.43853     1     3  Aruba      <NA>
## 4 -70.00415 12.50049     1     4  Aruba      <NA>
## 5 -70.06612 12.54697     1     5  Aruba      <NA>
## 6 -70.05088 12.59707     1     6  Aruba      <NA>
```

``` r
head(map_data("state"))
##        long      lat group order  region subregion
## 1 -87.46201 30.38968     1     1 alabama      <NA>
## 2 -87.48493 30.37249     1     2 alabama      <NA>
## 3 -87.52503 30.37249     1     3 alabama      <NA>
## 4 -87.53076 30.33239     1     4 alabama      <NA>
## 5 -87.57087 30.32665     1     5 alabama      <NA>
## 6 -87.58806 30.32665     1     6 alabama      <NA>
```


``` r
head(map_data("county"))
##        long      lat group order  region subregion
## 1 -86.50517 32.34920     1     1 alabama   autauga
## 2 -86.53382 32.35493     1     2 alabama   autauga
## 3 -86.54527 32.36639     1     3 alabama   autauga
## 4 -86.55673 32.37785     1     4 alabama   autauga
## 5 -86.57966 32.38357     1     5 alabama   autauga
## 6 -86.59111 32.37785     1     6 alabama   autauga
```


``` r
head(map_data("france"))
##       long      lat group order region subregion
## 1 2.557093 51.09752     1     1   Nord      <NA>
## 2 2.579995 51.00298     1     2   Nord      <NA>
## 3 2.609101 50.98545     1     3   Nord      <NA>
## 4 2.630782 50.95073     1     4   Nord      <NA>
## 5 2.625894 50.94116     1     5   Nord      <NA>
## 6 2.597699 50.91967     1     6   Nord      <NA>
```

Cool! We can see that lat, lon, group, order, region, and subregion are included. That makes plotting easy. Note that `coord_map()` can help preserve aspect ratios:


``` r
ggplot(map_data("world")) +
  geom_point(aes(x = long, y = lat, color = group), size = 0.5) +
  theme_void() +
  coord_map()
```

<img src="index_files/figure-html/unnamed-chunk-849-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Note that we can use `coord_map()` to do some pretty cool things!


``` r
ggplot(map_data("world")) +
  geom_point(aes(x = long, y = lat, color = group), size = 0.5) +
  theme_void() +
  coord_map(projection = "albers", lat0 = 39, lat1 = 45)
```

<img src="index_files/figure-html/unnamed-chunk-850-1.png" alt="" width="100%" style="display: block; margin: auto;" />

We can use filtering to produce maps of specific regions.


``` r
ggplot() +
  geom_polygon(
    data = filter(map_data("county"), region == "minnesota"),
    aes(x = long, y = lat, group = subregion, fill = subregion),
    color = "black"
  ) +
  theme_void() +
  coord_map()
```

<img src="index_files/figure-html/unnamed-chunk-851-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### maps with plots {-}

Please note that the Great Lakes are in map_data()!


``` r
filter(map_data("lakes"), region == "Great Lakes", subregion == "Superior") %>%
    ggplot() +
      geom_path(aes(x = long, y = lat)) +
      coord_map() +
      theme_minimal()
```

<img src="index_files/figure-html/unnamed-chunk-852-1.png" alt="" width="100%" style="display: block; margin: auto;" />

We can clean up the map by making different groups for geom_path() whenever two consecutive points are far apart:


``` r
# Step 1: Filter and prepare your data for Lake Superior (though yes, that includes Michigan and Huron)
lake_superior <- map_data("lakes") %>%
  filter(region == "Great Lakes", subregion == "Superior") %>%
  arrange(order)

# Step 2: Calculate distances between consecutive points
lake_superior <- lake_superior %>%
  mutate(lag_long = lag(long),
         lag_lat = lag(lat),
         dist_to_prev = geosphere::distHaversine(cbind(long, lat), cbind(lag_long, lag_lat))) # distHaversine calculates distances

# Step 3: Define a threshold (e.g., 50 km) and create the "distance_group"
threshold <- 50000  # 50 km
lake_superior <- lake_superior %>%
  mutate(distance_group = cumsum(ifelse(dist_to_prev > threshold | is.na(dist_to_prev), 1, 0)))

# Step 4: Plot the map with `distance_group`
ggplot(lake_superior, aes(x = long, y = lat, group = distance_group)) +
  geom_path() +
  coord_map() +
  theme_minimal()
```

<img src="index_files/figure-html/unnamed-chunk-853-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Now we could add some data. The next few examples use a dataset of per- and polyfluoroalkyl substance (PFAS) measurements from sites around Lake Superior. **Note: these are unpublished data from ongoing lab research, included here purely to illustrate the plotting techniques. The file is not distributed with the course, so the code below is shown for reference and will not run on your machine — focus on the mapping and layering approach rather than reproducing the figure.** We could do something simple like plot total abundances as the size of a point:


``` r
library(cowplot)
lake_superior_PFAS <- readMonolist(Sys.getenv("PFAS_DATA"))
lake_superior_PFAS %>%
  group_by(site, lon, lat) %>%
  summarize(total = sum(abundance)) -> lake_superior_PFAS_summarized

ggplot() +
  geom_path(
    data = filter(lake_superior, lat > 46, long < -84),
    aes(x = long, y = lat, group = distance_group)
  ) +
  geom_point(
    data =  lake_superior_PFAS_summarized,
    aes(x = lon, y = lat, size = total),
    color = "black"
  ) +
  coord_map() +
  theme_cowplot()
```

<img src="index_files/figure-html/unnamed-chunk-854-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Or we could do something more sophisticated like add pie charts at each point:



``` r
library(ggrepel)
lake_superior_PFAS <- readMonolist(Sys.getenv("PFAS_DATA"))

grouped_by_site <- filter(lake_superior_PFAS, component == "PFBA")
site_less_than_90lon <- filter(grouped_by_site, lon <= -90)
site_more_than_90lon <- filter(grouped_by_site, lon >= -90)

unique_sites <- unique(lake_superior_PFAS$site)
dataframe_of_pies <- list()
for (i in 1:length(unique_sites)) { #i=1
  this_site <- filter(lake_superior_PFAS, site == unique_sites[i])
  this_site %>%
    ggplot()+
    geom_col(aes(x = 1, y = abundance, fill = class_name), color = "black") +
    coord_polar(theta = "y") +
    theme_void() +
    scale_fill_brewer(palette = "Set1", guide = "none") -> this_sites_pie
  dataframe_of_pies[[i]] <- tibble(x = this_site$lon[1], y = this_site$lat[1], plot = list(this_sites_pie))
}
dataframe_of_pies <- do.call(rbind, dataframe_of_pies)

ggplot() +
  geom_path(
    data = filter(lake_superior, lat > 46, long < -84),
    aes(x = long, y = lat, group = distance_group)
  ) +
  geom_point(
    data =  lake_superior_PFAS,
    aes(x = lon, y = lat),
    color = "black"
  ) +
  geom_plot(
    data = dataframe_of_pies, aes(x = x, y = y, label = plot),
    vp.width = 1/20, hjust = 0.5, vjust = 0.5, alpha = 0.5
  ) +
  geom_label_repel(data = site_less_than_90lon, aes(x = lon, y = lat, label = site), size = 2.5,min.segment.length = 0.01) +
  geom_label(data = site_more_than_90lon, aes(x = lon, y = lat, label = site), size = 2.5) +
  coord_map() +
  theme_cowplot()
```

<img src="index_files/figure-html/unnamed-chunk-855-1.png" alt="" width="100%" style="display: block; margin: auto;" />

You can also access a high resolution shoreline dataset for Lake Superior with `getDataset("lake_superior_shoreline")`:


``` r
lake_superior_shoreline <- getDataset("lake_superior_shoreline")
shore <- lake_superior_shoreline

wide_view <- ggplot(shore) +
    geom_point(aes(y = lat, x = lon), size = 0.01) +
    coord_map() +
    theme_minimal()

zoom_view <- ggplot(filter(shore, lat < 47.2, lat > 46.6, lon < -90)) +
    geom_point(aes(y = lat, x = lon), size = 0.01) +
    coord_map() +
    theme_minimal()
    
plot_grid(wide_view, zoom_view, nrow = 1, rel_widths = c(1,2))
```

<img src="index_files/figure-html/unnamed-chunk-856-1.png" alt="" width="100%" style="display: block; margin: auto;" />


<hr>

## further reading {-}

- [State and County Maps in R with ggplot2](https://datavizpyr.com/how-to-make-us-state-and-county-level-maps-in-r/). A step-by-step tutorial showing how to create US state and county level choropleth maps using ggplot2 and the `map_data()` function.

- [Drawing beautiful maps programmatically with R, sf and ggplot2](https://r-spatial.org/r/2018/10/25/ggplot2-sf.html). A tutorial from the r-spatial project demonstrating how to use the `sf` package with ggplot2's `geom_sf()` to create publication-quality maps from spatial data.

- [ggtern: A package for the creation of ternary diagrams](https://www.jstatsoft.org/article/view/v087c03). The Journal of Statistical Software article introducing ggtern, which extends ggplot2 to support ternary diagrams for visualizing three-component compositional data.

<!-- ## exercises {-} -->

<!-- Using the `hawaii_aquifers` data set, please complete the following:

1. Choose one analyte and filter the data so only the rows for that analyte are shown.

2. Choose two of the aquifers. Are the mean abundances for your chosen analyte different in these two aquifers? Don't forget to test your data for normality and homogeneity of variance before selecting a statistical test. Use a plot to illustrate whether the means are similar or different.

3. Choose a second analyte, different from the first one you chose. Considering all the aquifers in the dataset, do any of them have the same abundance of this analyte? Again, don't forget about normality and homogeneity of variance tests. Use a plot to illustrate your answer.

4. Repeat #3 above, but switch the type of test used (i.e. use non-parametric if you used parametric for #3 and vice-versa). Compare the *p* values and *p* groups obtained by the two methods. Use a graphic to illustrate this. Why are they different? -->


# ai, climate and water {#ai-and-climate -}

::: {.chapter-card}

<div class="cc-title-slot"></div>

**Is AI bad for the climate, and for water?** It is a good question, especially knowing that the escape rooms that serve as many of this course's exercises were built with heavy help from AI models that wrote code, drew scenes and animated them, and verified answers to each puzzle. Every step in that process used electricity and water. This appendix explains where that cost comes from, puts it on the same scale as everyday and laboratory activities, estimates the total build cost, and sets that cost against the growing footprint of data centers. The chapter closes with an argument, not a calculation, for why the AI-enabled escape room exercises are worth it.

:::

<link rel="stylesheet" href="/integrated_bioanalytics/webr-cell.css?v=5">
<script>
window.WEBR_CELL_CONFIG = { packages: ["dplyr","ggplot2","readr"], datasets: [{ name: "impact_explorer", url: "/integrated_bioanalytics/data/impact_explorer.csv" }], setup: "suppressMessages({library(dplyr); library(ggplot2); library(readr)})" };
</script>

## models and AI {-}

A language model ("AI") writes its reply one token (a word or piece of a word) at a time, and every token takes a full pass through the model on specialized hardware in a data center. That process uses electricity, whose generation creates emissions in accordance with how the local energy grid generates power. Using a language model also requires water, in two places: data centers evaporate water to cool their hardware, and power plants evaporate water to cool their steam. For US data centers the power plant is the larger of the two by about twelve times, according to a Lawrence Berkeley National Laboratory report.

A coding agent, which is what assisted with creating the escape rooms linked in this book, is a language model placed in a loop with tools: it runs code, reads the result, and decides what to do next. On every turn it re-reads everything done so far. This means that a coding agent completing one task can process far more tokens than one chat reply. That is how the escape rooms were built, using many agent sessions.

## AI use impacts {-}

The data explorer below puts AI use on the same scale as everyday and laboratory activities. It opens on ten activities per tab, each rescaled to an amount of similar size so they can share an ordinary (linear) axis: one escape room rather than all of them, a one-way flight, a fume hood for a week rather than a year, and AI use in the tens of thousands. The tabs switch between carbon dioxide equivalents (CO2e, in kilograms) and water consumed (in liters), rows are ordered by their central estimate, and clicking a row shows how it was rescaled and lists its sources. Each bar spans a low and a high estimate and the tick marks a central value. A wide bar means the answer depends on details that are unclear or difficult to calculate. **All activities** switches to the full data set in its original units, where **Log scale** spaces the axis by powers of ten, orange rows come from this course, and purple rows are AI and data centers beyond it.

<iframe src="/integrated_bioanalytics/impact_explorer.html?view=compare" title="Impact Explorer" style="width:100%;height:820px;border:0;" loading="lazy"></iframe>

To me, three things stand out:

- **One person's chat use is small.** A hundred chatbot prompts come to about 0.01 to 0.13 kg CO2e, less than a single clothes-dryer cycle (about 0.9 kg). A 1/3-lb hamburger is about 15 kg for beef from beef herds (about 5 kg from dairy herds), and a return flight from Duluth to Los Angeles about 600 kg CO2e (500 to 700, by Google Flights' estimate).
- **Coding-agent work is heavier (escape room builds).** One average agent session from building the rooms is about 0.23 kg, as much as roughly 1,400 prompts, and months of sessions add up (see below).
- **The biggest impacts run largely without anyone deciding to run them.** A laboratory fume hood pulls heated air out through the roof around the clock. In a Duluth winter one hood comes to about 19 metric tons of CO2e a year (9 to 25 tons depending on the hood), more than one American's yearly CO2. I’m not arguing against fume hoods: they exist for an essential purpose, safety. My point is proportion. A pre-1950 house (like the one I live in) heated with gas through a Duluth winter is about 4.5 tons, and a -80 °C freezer 0.8 to 3 tons.

#### concept check {-}

The explorer's data are loaded here as `impact_explorer`. Fill in the blank with the ggplot2 scale function that spaces the x axis by powers of ten, then press Run.

<div class="webr-cell"><textarea class="webr-code">impact_explorer %>%
  filter(!is.na(co2_central)) %>%
  ggplot(aes(x = co2_central, y = reorder(activity, co2_central), color = category)) +
  geom_point(size = 3) +
  ____() +
  labs(x = "kg CO2e (central value)", y = NULL)</textarea></div>

<div class="selfcheck" data-answer="1" data-explain="One fume hood comes to about 19,200 kg CO2e a year in the central case, or about 53 kg a day. Building all the escape rooms comes to about 320 kg in the central case, which is 320 / 53, or about six days of one hood.">
<p class="scq">Self-check: using the central values, building all the escape rooms emits about as much CO2e as one fume hood running for how long?</p>
<label><input type="radio"> About six hours</label>
<label><input type="radio"> About six days</label>
<label><input type="radio"> About six months</label>
<label><input type="radio"> About six years</label>
</div>

<hr>

## water: withdrawn or consumed {-}

The water tab has two views, because water statistics use two measures. **Withdrawn** water is all the water taken from a river, lake, or aquifer. **Consumed** water is the part that does not go back: evaporated, built into a product, or taken up by a crop. A single-pass condenser, like those used in standard organic chemistry labs, on tap water withdraws about 400 liters in an eight-hour day, but almost none of it is consumed, because it runs down the drain to a treatment plant and is returned. A cooling tower is the opposite: much of its water leaves as vapor. US power plants withdraw about 44 liters per kilowatt-hour but consume only about 3. Rows for scientific laboratories appear only in the withdrawn view, because I could not find a source that gives a 'consumed' figure for lab tap water. For food, the explorer counts only irrigation water (the "blue" water footprint), not the rain that falls on fields.

Published figures for the water behind one chatbot reply disagree by about a hundredfold, because they count different things and assume different energy per reply:

| source | water per reply | what it counts |
|---|---|---|
| Google, median Gemini prompt (2025) | 0.26 mL | data-center cooling only |
| Li and colleagues, GPT-3 reply (2025 version) | about 17 mL | cooling plus power-plant water |
| Mistral, 400-token reply (2025) | 45 mL | inference plus server manufacture |

Google's and Mistral's figures are company disclosures and Li and colleagues' is a model; none of these has been independently audited. Adding power plant water to Google's figure gives about 1 mL total. Most of the remaining gap to 17 mL is energy per reply, as Li and colleagues modeled about 4 watt-hours for a GPT-3 reply (2023), while Google reported about 0.24 watt-hours for a median Gemini prompt (2025).

On the water tab, we can see a highly similar pattern to the one we saw for carbon, with much of that pattern in chemistry buildings. A water aspirator withdraws about 7,300 liters in an eight-hour day, an older autoclave left tempering its condensate about 11,000 liters a day, and one condenser-day (like an overnight reflux reaction) withdraws as much as roughly 36,000 Gemini prompts (power-plant water included, by this work's estimate). Much of that lab water returns to the river or lake. Still, in withdrawn terms the water attached to AI is often smaller than the water used without noticing, so the place to start saving water in a chemistry building is a recirculating chiller or a vacuum pump, not a chatbot.

#### concept check {-}

<div class="selfcheck" data-answer="1" data-explain="The condenser's tap water runs down the drain to a treatment plant and is returned, so it is withdrawn but very little of it is consumed. Because no source gives a consumed figure for lab tap water, the explorer shows the condenser only in the withdrawn view.">
<p class="scq">Self-check: why does the single-pass condenser appear in the explorer's withdrawn view but not its consumed view?</p>
<label><input type="radio"> Condenser water is too small to show on the chart</label>
<label><input type="radio"> Its water is returned through the drain, so little is consumed, and no source gives a consumed figure</label>
<label><input type="radio"> Lab water is not counted as freshwater</label>
</div>

<hr>

## how the escape rooms are built {-}

Each escape room in this book went through the steps below. Coding agents did most of the writing and checking, an image model and a video model made the art, and I chose or approved the work at every step marked *I review*. Nearly every step adds to one file per scenario, `scenario.json`, which grows from a one-paragraph escape into the complete game the player engine reads.

<!-- erflow:start (generated by teaching/CHEM5725/ai_climate_deck/flow_steps.py; edit there) -->
<style>
.erflow{font-size:0.82em;line-height:1.3;margin:1em 0;}
.erflow .legend{display:flex;flex-wrap:wrap;gap:.35em;margin-bottom:.6em;align-items:center;}
.erflow .tag{display:inline-block;border-radius:4px;padding:0 5px;font-size:.82em;font-weight:600;margin:1px 2px 1px 0;white-space:nowrap;}
.erflow .t-me{border:1px solid #6aa862;}
.erflow .ph{display:inline-block;border-radius:4px;padding:0 6px;font-size:.82em;font-weight:700;color:#fff;}
.erflow .grid{display:grid;grid-template-columns:repeat(4,1fr);gap:.45em;}
@media (max-width:720px){.erflow .grid{grid-template-columns:repeat(2,1fr);}}
.erflow .step{border:1px solid #8c8c8c;border-top:5px solid var(--c);border-radius:6px;padding:.4em .5em;background:rgba(128,128,128,.06);display:flex;flex-direction:column;}
.erflow .step .head{display:flex;gap:.4em;align-items:flex-start;font-weight:700;margin-bottom:.2em;}
.erflow .num{flex:0 0 1.5em;height:1.5em;border-radius:50%;background:var(--c);color:#fff;font-weight:700;display:flex;align-items:center;justify-content:center;font-size:.9em;}
.erflow .step p{margin:0 0 .3em;flex:1;}
.erflow .aside{border:1px dashed #999;border-radius:6px;padding:.4em .5em;}
.erflow .aside p{margin:0 0 .3em;}
.erflow .pano{position:relative;margin:1em 0 1.9em;}
.erflow .pano img{width:100%;display:block;border-radius:4px;}
.erflow .pano .pos{position:absolute;top:0;bottom:-1.4em;width:0;border-left:2px dashed rgba(255,255,255,.85);}
.erflow .pano .pos span{position:absolute;bottom:0;transform:translateX(-50%);font-size:.85em;white-space:nowrap;background:#333;color:#fff;padding:0 4px;border-radius:3px;}
.erflow .cap{font-size:1.05em;}
</style>
<div class="erflow">
<div class="legend"><span class="ph" style="background:#d9822b">Design</span><span class="ph" style="background:#5b9bd5">Specification</span><span class="ph" style="background:#7fb77e">Art</span><span class="ph" style="background:#8e7cc3">Finish and ship</span>&nbsp;<span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-model" style="background:#fbe6d4;color:#8a4310">image or video model</span><span class="tag t-check" style="background:#ececec;color:#333333">automated check</span><span class="tag t-me" style="background:#dcefd9;color:#245d1f">I review</span></div>
<div class="grid">
<div class="step" style="--c:#d9822b"><div class="head"><span class="num">1</span><span>Pick the chapter</span></div><p>Each chapter gets a pair of rooms. The first question: can the technique run in R inside a web browser (WebR)?</p><div><span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-me" style="background:#dcefd9;color:#245d1f">I review</span></div></div>
<div class="step" style="--c:#d9822b"><div class="head"><span class="num">2</span><span>Lock the escape</span></div><p>Check the inventories so the room repeats no setting, mood, way of traveling or puzzle, then write the final escape in exact detail before any puzzle exists.</p><p><b>The inventories.</b> Five lists shared by every scenario: settings, light and mood, travel mechanics, puzzle mechanics, and premise ideas.</p><div><span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-me" style="background:#dcefd9;color:#245d1f">I review: I rewrite it</span></div></div>
<div class="step" style="--c:#d9822b"><div class="head"><span class="num">3</span><span>Build the puzzle ladder</span></div><p>The analyses escalate one move at a time. Each answer is re-derived from the data: the exact value, one clear winner, and six or more wrong options from the data.</p><div><span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-check" style="background:#ececec;color:#333333">answer checks</span><span class="tag t-me" style="background:#dcefd9;color:#245d1f">I review</span></div></div>
<div class="step" style="--c:#d9822b"><div class="head"><span class="num">4</span><span>Write the blueprint</span></div><p>A one-line story, the stakes, a clock, and one story beat for each puzzle.</p><div><span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-me" style="background:#dcefd9;color:#245d1f">I review</span></div></div>
<div class="step" style="--c:#d9822b"><div class="head"><span class="num">5</span><span>Research the place, build the world</span></div><p>Theme-park research, a grey block model of the whole world, then painted aerials.</p><div><span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-model" style="background:#fbe6d4;color:#8a4310">image model</span><span class="tag t-check" style="background:#ececec;color:#333333">critic</span><span class="tag t-me" style="background:#dcefd9;color:#245d1f">I review</span></div></div>
<div class="step" style="--c:#d9822b"><div class="head"><span class="num">6</span><span>Lay out the rooms</span></div><p>Each room is a viewpoint in the world, each connection a real door, bridge or lift, and each lock a visible object. A proof checks that no player can be stranded.</p><div><span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-check" style="background:#ececec;color:#333333">no-strand proof</span><span class="tag t-me" style="background:#dcefd9;color:#245d1f">I review</span></div></div>
<div class="step" style="--c:#5b9bd5"><div class="head"><span class="num">7</span><span>Write a scene spec for each room</span></div><p>Each 360&deg; room is a list of elements placed at seven positions around the viewer (panorama below).</p><div><span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-check" style="background:#ececec;color:#333333">5 AI reviewers</span><span class="tag t-check" style="background:#ececec;color:#333333">preflight</span></div></div>
<div class="step" style="--c:#5b9bd5"><div class="head"><span class="num">8</span><span>Write the puzzle text</span></div><p>Every prompt, answer option, hint and feedback message.</p><div><span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-check" style="background:#ececec;color:#333333">cold-reader test</span></div></div>
<div class="step" style="--c:#7fb77e"><div class="head"><span class="num">9</span><span>Paint, check and animate</span></div><p>An image model (gpt-image) paints a 3072 &times; 1024 panorama. Checks: walkable, no seam, correct projection, every object shown. A video model on the Busta lab's DGX makes a looping clip.</p><div><span class="tag t-model" style="background:#fbe6d4;color:#8a4310">image model</span><span class="tag t-model" style="background:#fbe6d4;color:#8a4310">video model</span><span class="tag t-check" style="background:#ececec;color:#333333">4 checks</span><span class="tag t-me" style="background:#dcefd9;color:#245d1f">I review every one</span></div></div>
<div class="step" style="--c:#8e7cc3"><div class="head"><span class="num">10</span><span>Close out</span></div><p>Sounds and music, doors, the debrief, and the key that grades completion codes.</p><div><span class="tag t-agent" style="background:#e3eefa;color:#1f4f82">coding agent</span><span class="tag t-check" style="background:#ececec;color:#333333">test suites</span><span class="tag t-me" style="background:#dcefd9;color:#245d1f">I review</span></div></div>
<div class="step" style="--c:#8e7cc3"><div class="head"><span class="num">11</span><span>Publish and play</span></div><p>Plain files on GitHub Pages, no game server. A JavaScript player shows the rooms, WebR runs real R, and escaping writes a completion code into a PDF for Canvas.</p><div></div></div>
</div>
<div class="pano"><img src="https://thebustalab.github.io/integrated_bioanalytics/images/ai_climate_harvest_panorama.jpg" alt="The stack yard panorama from the Harvest scenario, unrolled, with the seven scene-spec positions marked">
<div class="pos" style="left:8%"><span>far left</span></div><div class="pos" style="left:20%"><span>to the left</span></div><div class="pos" style="left:36%"><span>just left of center</span></div><div class="pos" style="left:50%"><span>dead ahead</span></div><div class="pos" style="left:64%"><span>just right of center</span></div><div class="pos" style="left:80%"><span>to the right</span></div><div class="pos" style="left:92%"><span>far right</span></div></div>
<div class="cap"><b>The seven positions,</b> shown on the finished stack yard from the Harvest scenario, unrolled flat. Its spec begins: <i>"the gravel stack yard of an English experimental farm at harvest, among tall thatched corn ricks..."</i> The left and right edges are the same line, directly behind the viewer, so the spec keeps that seam on calm background.</div>
</div>
<!-- erflow:end -->

Most of these steps are text written and checked by coding agents, and in the central estimate about 90% of the build energy went to those agent sessions (see below). The image and video work makes up most of the rest.

<hr>

## escape room costs {-}

Here, we have estimated the electricity used to build every escape room linked in this book: image generation, video rendering on the Busta lab's own computer, and the agent sessions that wrote and tested the code. Image and video counts were measured, and the lab computer's power partly measured (energy per image and per agent token were modeled, because no provider publishes them). Training the models and manufacturing chips and data centers are not included. Electricity was converted based on the EPA's figure for the northern Minnesota grid (0.42 kg CO2e per kWh) and the US-average power-plant water consumption (about 3.1 liters per kWh), plus on-site cooling for cloud computation.

| | low | central | high |
|---|---|---|---|
| CO2e (kg) | 69 | ~320 | ~2,400 |
| water consumed (L) | ~550 | ~2,900 | ~24,000 |
| water withdrawn (L) | ~7,200 | ~34,000 | ~260,000 |

In the central case about 90% of the energy went to agent work, which is also the least certain term, so the high case is about 35 times the low. The columns are scenarios, not hard limits. The central estimate is about half of one Duluth to Los Angeles return flight (the high case is about four), about six days of one fume hood, and about three and a half cotton T-shirts' worth of consumed water. The rooms are also a one-time build used many times: with 20 to 25 students a year spending 30 to 60 minutes in each of the 20 live scenarios for ten years (about 2,000 to 5,000 student-hours), the build adds about 0.09 kg CO2e and 0.8 liters of water consumed per student-hour in the central case.

## offsets {-}

To compensate for the water and energy use of building the escape rooms linked in this book, I donated money to (purchased offsets from) carbon and water offset programs sized to the worst case of every assumption, beyond the high column above, using the Lawrence Berkeley National Laboratory's higher power-plant water factor for data center electricity (4.5 liters per kWh): about 6 metric tons of CO2e and 81,000 liters of water, rounded up.

- **Carbon: 14,000 pounds (about 6.4 metric tons) of CO2e**, through Terrapass, whose projects are registered with verified registries such as Verra, the American Carbon Registry and the Climate Action Reserve.
- **Water: 22 Water Restoration Certificates** from the Bonneville Environmental Foundation, each of which pays to return 1,000 gallons to a freshwater source in need (about 83,000 liters in all).

I acknowledge that offsets are a backstop, not a license to consume, and their quality varies. West and colleagues found that only about 6% of the forest-protection credits they examined were linked to real, additional reductions in deforestation, and a water certificate restores flow in some stressed watershed, not necessarily where the electricity's water was used.

## the bigger picture {-}

None of my presentation above means the concern about AI is overblown. Those concerns are about scale, and they are real. The International Energy Agency estimates that data centers used about 1.5% of the world's electricity in 2024 and projects more than a doubling by 2030, with AI growing fastest. US data centers used about 4.4% of the nation's electricity in 2023, and consumed about 66 billion liters of water on site and nearly 800 billion liters at power plants.

Water adds a twist carbon does not have: location. A kilogram of CO2 warms the planet the same wherever it is emitted, but a liter drawn from Lake Superior (the Great Lakes hold about a fifth of the world's surface fresh water) is not a liter pumped from a falling aquifer in Arizona. Data centers are now being proposed near Duluth. In July 2026 Google told the Hermantown city council that its proposed site would not use evaporative cooling. Dry cooling generally trades water for electricity, and each extra kilowatt-hour consumes water at the power plant. A 2025 Minnesota law requires the Department of Natural Resources to ensure that water-saving measures are considered, and conflicts with other water users addressed, when a data center would consume, or be supplied, more than 100 million gallons a year.

## why I think the escape rooms are worth it {-}

The statistics above show that climate and water impacts of AI are an aggregate problem. Such problems are difficult to solve, and there are no clear answers. However, I believe that our hopes lie in clean energy and good energy and water policies. If those are what we must aim for to truly solve such problems, those are things that only people can carry out: we must design the batteries, write and enforce the regulations, and check whether an emissions disclosure or an offset project's claims are true. That sort of effort requires people with expertise in measuring, modeling, and reasoning with data. This course helps students develop exactly those skills, and the escape rooms are the best way I have found to keep students practicing those skills for hours rather than minutes. Yes, I could have built simpler exercises with a smaller footprint. However, I believe the rooms buy more practice, for more students, over more years, and that the people this practice trains are part of how the larger problem gets solved.

<script type="module" src="/integrated_bioanalytics/webr-cell.js?v=5"></script>

<hr>

## datasets to explore {-}

The four datasets below are real measurements and published compilations, lightly cleaned (columns renamed, units stated in each column name). Download each file, save it somewhere you can find it, and read it into RStudio with `read_csv()` and the file's path (see *data import* in the appendix chapter on installation). Each set of questions uses techniques from the chapters on wrangling, visualization, comparing means, regression models and dimensional reduction.

### water used by power plants {-}

<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;margin:10px 0 14px;">
<a href="/integrated_bioanalytics/data/ai_climate/power_plant_water.csv" download="power_plant_water.csv" style="flex:none;"><img src="https://thebustalab.github.io/integrated_bioanalytics/images/ai_climate_ds_power_plant_water.png" alt="Bar chart of the number of published water estimates for each type of power plant" style="width:180px;height:120px;object-fit:contain;border-radius:10px;display:block;border:1px solid rgba(128,128,128,.35);"></a>
<div>
<a href="/integrated_bioanalytics/data/ai_climate/power_plant_water.csv" download="power_plant_water.csv" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">power_plant_water.csv</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Download the CSV &middot; dataset to explore</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">Water withdrawn and consumed per megawatt-hour, by fuel and cooling system (NREL)</div>
</div>
</div>

Each row is one published estimate of the water a type of power plant uses per megawatt-hour of electricity, compiled by the National Renewable Energy Laboratory (Macknick and colleagues, 2012). `measure` says whether the value is water **withdrawn** or water **consumed**; `fuel`, `technology` and `cooling_system` describe the plant; `study` names the original source.

1. Add a column converting `gallons_per_MWh` to liters per kilowatt-hour (1 gallon = 3.785 liters; 1 MWh = 1,000 kWh). Using only the consumption rows, which fuel has the highest median water consumption per kWh, and which two have almost none?
2. Compare once-through and recirculating cooling twice: once for water withdrawn and once for water consumed. Plot each comparison, choose an appropriate test, and describe what happens. How does this explain why a power plant can return most of the water it takes in?
3. Using only the consumption rows, compare consumption among the dry, hybrid, once-through, pond and recirculating cooling systems with a post hoc test. Which cooling system differs from the most others?

### power drawn by the Busta lab GPU {-}

<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;margin:10px 0 14px;">
<a href="/integrated_bioanalytics/data/ai_climate/lab_gpu_power.csv" download="lab_gpu_power.csv" style="flex:none;"><img src="https://thebustalab.github.io/integrated_bioanalytics/images/ai_climate_ds_lab_gpu_power.png" alt="Line chart of the lab GPU's power over a 2.5-minute excerpt" style="width:180px;height:120px;object-fit:contain;border-radius:10px;display:block;border:1px solid rgba(128,128,128,.35);"></a>
<div>
<a href="/integrated_bioanalytics/data/ai_climate/lab_gpu_power.csv" download="lab_gpu_power.csv" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">lab_gpu_power.csv</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Download the CSV &middot; dataset to explore</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">Power drawn by the Busta lab's GPU during escape-room video rendering</div>
</div>
</div>

Readings logged about every 10 seconds from the graphics processor (GPU) in the lab's DGX computer on November 20, 2026, during the video rendering used to build the escape rooms: the power the GPU alone drew (`gpu_power_watts`; the whole computer draws more) and how busy it was (`gpu_utilization_percent`).

1. Plot power against time. How long does the record cover, and how many distinct states does the GPU appear to switch between?
2. Label each reading as busy (utilization of 50% or more) or idle (5% or less), and compare the power drawn in the two states with an appropriate test. What is the mean power in each state?
3. Build a linear regression of power on utilization. How many watts does each extra percentage point of utilization cost, and what power does the model predict at 100%? Looking at your plot from question 1, what is unusual about the spread of the predictor here?
4. Treat each reading as lasting 10 seconds and add up the energy used over the whole record, in watt-hours. Using the northern Minnesota grid factor from this chapter (0.42 kg CO2e per kWh), how many grams of CO2e is that?

### the footprint of foods {-}

<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;margin:10px 0 14px;">
<a href="/integrated_bioanalytics/data/ai_climate/food_footprints.csv" download="food_footprints.csv" style="flex:none;"><img src="https://thebustalab.github.io/integrated_bioanalytics/images/ai_climate_ds_food_footprints.png" alt="Bar chart of water withdrawn per kilogram for six fruits and vegetables" style="width:180px;height:120px;object-fit:contain;border-radius:10px;display:block;border:1px solid rgba(128,128,128,.35);"></a>
<div>
<a href="/integrated_bioanalytics/data/ai_climate/food_footprints.csv" download="food_footprints.csv" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">food_footprints.csv</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Download the CSV &middot; dataset to explore</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">Emissions, water and land per kilogram for 38 foods (Poore and Nemecek, 2018)</div>
</div>
</div>

Greenhouse gas emissions, freshwater withdrawals and land use per kilogram of 38 foods, from the global meta-analysis of Poore and Nemecek (2018), as published by Our World in Data. `origin` marks foods from animals and from plants.

1. Which five foods have the highest greenhouse gas emissions per kilogram? How many times higher is beef from beef herds than tofu?
2. Do animal foods emit more per kilogram than plant foods? Check whether each group is normally distributed, then choose and run the appropriate test.
3. Footprints span several orders of magnitude, so take the log10 of all three. One food has a withdrawal of zero: which one, why might that be, and what does it do to a logarithm? After removing it, build two regressions: log water withdrawn on log emissions, and log land use on log emissions. Which footprint tracks emissions more closely?
4. Run a PCA on the three log-transformed footprints. What do the loadings say Dim_1 represents? Which plant foods sit among the animal foods on Dim_1, and which food stands out on Dim_2?

### how clean is each country's electricity? {-}

<div style="display:flex;gap:16px;align-items:flex-start;max-width:640px;margin:10px 0 14px;">
<a href="/integrated_bioanalytics/data/ai_climate/electricity_mix.csv" download="electricity_mix.csv" style="flex:none;"><img src="https://thebustalab.github.io/integrated_bioanalytics/images/ai_climate_ds_electricity_mix.png" alt="Stacked area chart of Denmark's electricity sources from 2000 to 2024" style="width:180px;height:120px;object-fit:contain;border-radius:10px;display:block;border:1px solid rgba(128,128,128,.35);"></a>
<div>
<a href="/integrated_bioanalytics/data/ai_climate/electricity_mix.csv" download="electricity_mix.csv" style="font-weight:700;font-size:17px;color:inherit;text-decoration:none;">electricity_mix.csv</a>
<div style="opacity:.65;font-size:13px;margin-top:2px;">Download the CSV &middot; dataset to explore</div>
<div style="margin-top:8px;font-size:13px;line-height:1.4;">Carbon intensity and energy sources by country, 2000 to 2024 (Our World in Data)</div>
</div>
</div>

For each country and year from 2000 to 2024 (countries generating at least 1 terawatt-hour a year), the carbon intensity of its electricity in grams of CO2e per kWh, its electricity use per person, its total generation, and the percentage of its electricity from each source, compiled by Our World in Data from the Ember and Energy Institute datasets.

1. Filter to 2024. Which five countries have the cleanest and the dirtiest electricity? Where does the United States rank?
2. For the United States, China, India, France, Germany, the United Kingdom, Poland and Canada, plot carbon intensity from 2000 to 2024. Then calculate each country's percentage change between 2000 and 2024. Which fell the most, and which barely changed?
3. Using the 2024 rows, build a regression of carbon intensity on `coal_percent` alone, then on `coal_percent`, `gas_percent` and `oil_percent` together. How does r-squared change, and why does coal alone explain so little? (Hint: look at the countries with low coal but high carbon intensity.)
4. Use the three-predictor model to predict the carbon intensity of each country from its mix. How close is the prediction for the United States, and what does each coefficient mean in grams of CO2e per kWh?

<hr>

## sources {-}

- International Energy Agency, [*Energy and AI*, executive summary](https://www.iea.org/reports/energy-and-ai/executive-summary) (2025) and [*Key Questions on Energy and AI*, executive summary](https://www.iea.org/reports/key-questions-on-energy-and-ai/executive-summary) (2026).
- US Department of Energy, [report on data-center electricity demand](https://www.energy.gov/articles/doe-releases-new-report-evaluating-increase-electricity-demand-data-centers) (Lawrence Berkeley National Laboratory, 2024).
- Shehabi and colleagues, [2024 United States Data Center Energy Usage Report](https://eta-publications.lbl.gov/sites/default/files/2024-12/lbnl-2024-united-states-data-center-energy-usage-report_1.pdf) (Lawrence Berkeley National Laboratory, 2024; water figures on p. 55).
- US EPA, [eGRID summary data](https://www.epa.gov/egrid/summary-data) (eGRID2023).
- Google, [Measuring the environmental impact of AI inference](https://cloud.google.com/blog/products/infrastructure/measuring-the-environmental-impact-of-ai-inference) (2025).
- Li, Yang, Islam and Ren, [Making AI less "thirsty"](https://arxiv.org/abs/2304.03271) (arXiv, version 5, 2025).
- Luccioni, Jernite and Strubell, [Power hungry processing](https://arxiv.org/html/2311.16863v3) (FAccT 2024).
- Bai and colleagues, [token use by coding agents](https://arxiv.org/abs/2604.22750) (arXiv preprint, 2026).
- Engman, [The energy consumption of fume hoods at the University of Minnesota Duluth](https://conservancy.umn.edu/server/api/core/bitstreams/bbadc66b-f50f-4c35-abcc-d88bde024337/content) (UMD Sustainability, 2011), and Mills and Sartor, [Energy use and savings potential for laboratory fume hoods](https://ideas.repec.org/a/eee/energy/v30y2005i10p1859-1864.html) (*Energy*, 2005).
- US Energy Information Administration, [space heating in older Midwest homes](https://www.eia.gov/todayinenergy/detail.php?id=57321) (2023), and US EPA, [Greenhouse Gas Equivalencies Calculator: calculations and references](https://www.epa.gov/energy/greenhouse-gas-equivalencies-calculator-calculations-and-references) (natural gas, vehicles).
- US Department of Energy, [energy-efficient laboratory refrigerators and freezers](https://www.energy.gov/node/4310028), and Our World in Data, [CO2 emissions of the United States](https://ourworldindata.org/co2/country/united-states).
- Poore and Nemecek (2018) via Our World in Data: [greenhouse gas emissions per kilogram of food](https://ourworldindata.org/grapher/ghg-per-kg-poore) and [freshwater withdrawals per kilogram of food](https://ourworldindata.org/grapher/water-withdrawals-per-kg-poore).
- West and colleagues, *Science* 381:873 (2023), [doi:10.1126/science.ade3535](https://doi.org/10.1126/science.ade3535), summarized by the [University of Cambridge](https://www.energy.cam.ac.uk/news/millions-carbon-credits-are-generated-overestimating-forest-preservation).
- Google Flights, [per-flight emissions estimate](https://www.google.com/travel/flights), Duluth to Los Angeles (250 to 350 kg CO2e one way, doubled for the return).
- Terrapass, [carbon offsets for individuals and families](https://terrapass.com/product/productindividuals-families/).
- Bonneville Environmental Foundation, [Water Restoration Certificate fact sheet](https://www.b-e-f.org/wrc-fact-sheet/).
- Elsworth and colleagues (Google), [Measuring the environmental impact of delivering AI at Google scale](https://services.google.com/fh/files/misc/measuring_the_environmental_impact_of_delivering_ai_at_google_scale.pdf) (2025), and Google, [2025 Environmental Report](https://www.gstatic.com/gumdrop/sustainability/google-2025-environmental-report.pdf).
- Altman, [The gentle singularity](https://blog.samaltman.com/the-gentle-singularity) (2025).
- Mistral AI, [Our contribution to a global environmental standard for AI](https://mistral.ai/news/our-contribution-to-a-global-environmental-standard-for-ai) (2025).
- Mekonnen and Hoekstra, [The green, blue and grey water footprint of crops and derived crop products](https://hess.copernicus.org/articles/15/1577/2011/) (*Hydrology and Earth System Sciences*, 2011), [The green, blue and grey water footprint of farm animals and animal products](https://www.waterfootprint.org/resources/Report-48-WaterFootprint-AnimalProducts-Vol1.pdf) (UNESCO-IHE, 2010), and [National water footprint accounts](https://waterfootprint.org/media/downloads/Report50-NationalWaterFootprints-Vol1.pdf) (UNESCO-IHE, 2011).
- Rushforth and Ruddell, [A spatially detailed blue water footprint of the United States economy](https://hess.copernicus.org/articles/22/3007/2018/hess-22-3007-2018.html) (*Hydrology and Earth System Sciences*, 2018).
- US Geological Survey, [Estimated use of water in the United States in 2015](https://pubs.usgs.gov/fs/2018/3035/fs20183035.pdf) (fact sheet, 2018), and US EPA WaterSense, [Fix a Leak Week](https://www.epa.gov/watersense/fix-leak-week).
- US EPA and International Institute for Sustainable Laboratories, [Laboratory water efficiency guide](https://www.epa.gov/system/files/documents/2022-06/ws-I2SL-Laboratory-Water-Efficiency-Guide.pdf); University of Alabama at Birmingham, [Green Labs: conserving thousands of gallons of water](https://www.uab.edu/sustainability/news/uab-green-labs-conserving-thousands-of-gallons-of-water); University of Iowa, [lab water conservation](https://sustainability.lab.uiowa.edu/initiatives/water-conservation).
- Clark, Horner and Harto, [Life cycle water consumption for shale gas and conventional natural gas](https://www.osti.gov/biblio/1395029-life-cycle-water-consumption-shale-gas-conventional-natural-gas) (*Environmental Science and Technology*, 2013), and Water Calculator, [The water footprint of energy](https://watercalculator.org/footprint/the-water-footprint-of-energy/).
- US EPA, [Great Lakes facts and figures](https://www.epa.gov/greatlakes/great-lakes-facts-and-figures).
- KQDS Fox21, [Google presents AUAR draft and talks water usage to Hermantown City Council](https://www.fox21online.com/news/local/google-presents-auar-draft-and-talks-water-usage-to-hermantown-city-council/article_707e9165-fb74-4cfe-97e8-27f1095b02be.html) (July 2026).
- Macknick, Newmark, Heath and Hallett, [Operational water consumption and withdrawal factors for electricity generating technologies](https://iopscience.iop.org/article/10.1088/1748-9326/7/4/045802) (*Environmental Research Letters*, 2012); data from [OpenEI](https://data.openei.org/files/390/summarywaterfactorsopenei.xlsx).
- Our World in Data, [energy dataset](https://github.com/owid/energy-data) (electricity data from Ember and the Energy Institute).
- Minnesota Statutes, [section 103G.271](https://www.revisor.mn.gov/statutes/cite/103G.271) (water-use permits; subdivision 5b covers data centers, added in 2025).


# datasets {-}

## alaska_lake_data {-}

The Alaska Lake Data was collected as part of a water quality monitoring initiative across various lakes in protected national parks, aimed at assessing the chemical composition and environmental conditions of these unique ecosystems. Researchers took water samples from several lakes, measuring key environmental parameters like water temperature and pH, along with analyzing the abundance of different chemical elements, such as carbon, nitrogen, and phosphorus. By comparing the concentrations of both bound and free elements, the study aimed to understand the health of these aquatic environments and the impact of natural and anthropogenic factors on the water chemistry. The dataset will be used to inform conservation strategies for maintaining the ecological balance in these sensitive regions.
- lake (Categorical): The name of the lake from which the water sample was collected. This refers to the sample.
- park (Categorical): The park or national park code where the lake is located. This is part of the sample identification.
water_temp (Continuous): The water temperature (in degrees Celsius) of the sample at the time of collection. This is an analyte describing an environmental condition of the sample.
- pH (Continuous): The pH value of the water, representing its acidity or alkalinity. This is an analyte providing an environmental characteristic of the sample.
- element (Categorical): The chemical element being measured in the water (e.g., C for carbon, N for nitrogen). This is an analyte.
- mg_per_L (Continuous): The concentration (in milligrams per liter) of the corresponding analyte from the element column, indicating the abundance of each analyte in the water sample.
- element_type (Categorical): Describes whether the element is in a "bound" or "free" state, providing context for the form of the analyte.

## algae_data {-}

This dataset was generated as part of a study investigating the biochemical composition of different algae strains under varying harvesting conditions. The goal of the research was to examine how different algae strains and harvesting regimes affect the abundance of various chemical species, particularly fatty acids and amino acids, which have potential applications in biofuel production and nutritional supplements. Replicates were performed to ensure consistency, and a wide range of chemical species was measured to provide insights into the algae's metabolic profile and its response to environmental or harvesting changes.

- replicate (Categorical): The replicate number of the sample for the experiment, indicating which iteration of the algae sample was analyzed.
- algae_strain (Categorical): The specific strain of algae used in the experiment (e.g., "Tsv1"). This refers to the strain from which each sample was collected.
- harvesting_regime (Categorical): The method or condition under which the algae sample was harvested (e.g., "Heavy" regime).
- chemical_species (Categorical): The type of chemical species or analyte measured in the algae sample, including various fatty acids (FAs) and amino acids (Aas).
- abundance (Continuous): The measured abundance of the chemical species or analyte in the algae sample, expressed in a continuous quantitative form (e.g., mg/L or similar units).

## beer_components {-}

This dataset captures the volatile compounds released from different ingredients like barley and corn, likely as part of a study on food aroma profiles. Researchers measured the abundance of specific analytes (such as 2-Methylpropanal) and classified them by chemical group (e.g., Aldehydes). The goal is to assess how different ingredients contribute to the overall aroma by linking each analyte to sensory descriptors, which include odor characteristics such as "Green," "Pungent," and "Malty." The dataset could be useful in food science research.

- ingredient (Categorical): The ingredient from which the analytes were measured (e.g., "barley," "corn"). This refers to the ingredient from which the sample was collected.
- replicate (Categorical): The replicate number of the sample for the experiment, indicating the repetition of the measurement for consistency.
- analyte (Categorical): The specific volatile compound or chemical measured in the ingredient (e.g., "2-Methylpropanal").
- analyte_class (Categorical): The chemical classification of the analyte (e.g., "Aldehyde").
- abundance (Continuous): The concentration of the analyte measured in the sample, likely in a quantitative unit such as mg/L.
- analyte_odor (Categorical): A sensory descriptor for the odors associated with the analyte, listed as a combination of descriptors (e.g., "Green; Pungent; Burnt; Malty; Toasted").

## hawaii_aquifers {-}

This dataset represents water quality measurements from various wells within an aquifer system, collected as part of a study on groundwater composition. Researchers measured the abundance of different dissolved elements and compounds, such as silica (SiO2) and chloride (Cl), from different wells in an aquifer. The dataset could be used to assess the chemical profile of groundwater and monitor any changes in water quality over time. Note the absence of geospatial data (latitude and longitude) for certain samples, and note that some samples come from the same well and aquifer but have different latitude and longitude coordinates.

- aquifer_code (Categorical): The code assigned to identify the aquifer system (e.g., "aquifer_1") that the sample came from.
- well_name (Categorical): The name of the well from which the water sample was collected (e.g., "Alewa_Heights_Spring").
- longitude (Continuous): The longitudinal coordinates of the well location from which the sample was take.
- latitude (Continuous): The latitudinal coordinates of the well location from which the sample was take.
- analyte (Categorical): The specific dissolved compound or element measured in the water sample (e.g., "SiO2," "Cl").
- abundance (Continuous): The concentration of the analyte in the water sample, expressed in a quantitative unit (mg/L).

## hops_components {-}

This dataset contains detailed information on various hop varieties used in brewing, including their country of origin, brewing usage (aroma or bittering), and the chemical composition of their essential oils and acids. The dataset serves as a resource for brewers to select hop varieties based on their aroma profiles and chemical content, such as alpha acids and essential oils like humulene and myrcene, which influence the bitterness, flavor, and aroma of beer. The goal of this dataset is to help optimize the hop selection process in brewing for specific flavor profiles and brewing techniques like dry hopping or bittering.

- hop_variety (Categorical): The specific variety of hop used (e.g., "Cascade," "Chinook").
- hop_origin (Categorical): The country of origin for the hop variety (e.g., "USA," "England").
- hop_brewing_usage (Categorical): The primary use of the hop in brewing, either for aroma or bittering, or techniques like dry hopping.
- hop_aroma (Categorical): The sensory description of the hop's aroma profile, which can include terms like "floral," "citrus," or "spicy."
- total_oil (Continuous): The total essential oil content of the hop, typically measured in milliliters per 100 grams.
- alpha_acids (Continuous): The percentage of alpha acids in the hop, which contribute to the bitterness of the beer.
- beta_acids (Continuous): The percentage of beta acids in the hop, which also contribute to the bitterness but degrade more slowly over time.
- humulene (Continuous): A compound contributing to the hop's woody, earthy aroma.
- myrcene (Continuous): A compound that contributes to the hop's citrus and floral aroma.
- humulone (Continuous): Another compound found in hop oils, related to bitterness and aroma.
- caryophyllene (Continuous): A compound contributing to spicy, peppery aromas.
- farnesene (Continuous): A compound contributing to green, woody, or fruity aromas.

<!-- start R FAQ -->
# r faq {-}

## Updating R and R Packages {-}

Checking and updating your version of R is covered in the installation chapter under *checking your R version*, and updating the course package under *keeping phylochemistry up to date*.

## ordering {-}

A list of numeric element has an inherent order to it: -inf -> +inf. A list of character element also has an inherent order to it: A -> Z, or if it's a mixed number and letter list (which is interpreted by R as a character list): 0 -> 9 -> A -> Z.

However, there are cases where we will want a list of character elements to have some order other than A -> Z. In these cases, we want to convert the list of character elements into a list of factor elements. Factors are lists of character elements that have an inherent order that is not A -> Z. For example, in the plot below, the y axis is not, perhaps, in the "correct" order:


``` r
ggplot(periodic_table) +
  geom_point(aes(y = group_number, x = atomic_mass_rounded))
```

<img src="index_files/figure-html/unnamed-chunk-40-1.png" alt="" width="100%" style="display: block; margin: auto;" />

How do we fix this? We need to convert the column `group_number` into a list of factors that have the correct order (see below). For this, we will use the command `factor`, which will accept an argument called `levels` in which we can define the order the the characters should be in:


``` r
periodic_table$group_number <- factor(
  periodic_table$group_number,
  levels = c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", "18", "lanthanides", "actinides")
)

periodic_table
## # A tibble: 118 × 41
##    atomic_number element_name atomic_symbol group_number
##            <dbl> <chr>        <chr>         <fct>       
##  1             1 hydrogen     H             1           
##  2             2 helium       He            18          
##  3             3 lithium      Li            1           
##  4             4 beryllium    Be            2           
##  5             5 boron        B             13          
##  6             6 carbon       C             14          
##  7             7 nitrogen     N             15          
##  8             8 oxygen       O             16          
##  9             9 fluorine     F             17          
## 10            10 neon         Ne            18          
## # ℹ 108 more rows
## # ℹ 37 more variables: period <dbl>,
## #   atomic_mass_rounded <dbl>, melting_point_C <dbl>,
## #   boiling_point_C <dbl>, state_at_RT <chr>,
## #   density_g_per_mL <dbl>,
## #   electronegativity_pauling <dbl>,
## #   first_ionization_poten_eV <dbl>, …
```

Notice that now when we look at the type of data that is contained in the column `group_number` it says "<fct>". This is great! It means we have converted that column into a list of factors, instead of characters. Now what happens when we make our plot?


``` r
ggplot(periodic_table) +
  geom_point(aes(y = group_number, x = atomic_mass_rounded))
```

<img src="index_files/figure-html/unnamed-chunk-42-1.png" alt="" width="100%" style="display: block; margin: auto;" />

VICTORY!

## column manipulation {-}


How to select specific columns:


``` r
alaska_lake_data %>%
  select(water_temp, pH)
## # A tibble: 220 × 2
##    water_temp    pH
##         <dbl> <dbl>
##  1       6.46  7.69
##  2       6.46  7.69
##  3       6.46  7.69
##  4       6.46  7.69
##  5       6.46  7.69
##  6       6.46  7.69
##  7       6.46  7.69
##  8       6.46  7.69
##  9       6.46  7.69
## 10       6.46  7.69
## # ℹ 210 more rows
```

How to remove certain columns:

``` r
alaska_lake_data %>%
  select(!water_temp)
## # A tibble: 220 × 6
##    lake            park     pH element mg_per_L element_type
##    <chr>           <chr> <dbl> <chr>      <dbl> <chr>       
##  1 Devil_Mountain… BELA   7.69 C          3.4   bound       
##  2 Devil_Mountain… BELA   7.69 N          0.028 bound       
##  3 Devil_Mountain… BELA   7.69 P          0     bound       
##  4 Devil_Mountain… BELA   7.69 Cl        10.4   free        
##  5 Devil_Mountain… BELA   7.69 S          0.62  free        
##  6 Devil_Mountain… BELA   7.69 F          0.04  free        
##  7 Devil_Mountain… BELA   7.69 Br         0.02  free        
##  8 Devil_Mountain… BELA   7.69 Na         8.92  free        
##  9 Devil_Mountain… BELA   7.69 K          1.2   free        
## 10 Devil_Mountain… BELA   7.69 Ca         5.73  free        
## # ℹ 210 more rows
```

## user color palettes {-}

Suppose we want to create a specific color palette for each pack in `alaska_lake_data`. There are three unique parks:


``` r
unique(alaska_lake_data$park)
## [1] "BELA" "GAAR" "NOAT"
```

First we define the colors we want:


``` r
custom_colors_for_lakes <- c("#1a9850", "#ffffbf", "#d73027")
custom_colors_for_lakes
## [1] "#1a9850" "#ffffbf" "#d73027"
```

Then we name that vector according to which park we want to be which color:


``` r
names(custom_colors_for_lakes) <- c("GAAR", "NOAT", "BELA")
custom_colors_for_lakes
##      GAAR      NOAT      BELA 
## "#1a9850" "#ffffbf" "#d73027"
```

Now we feed that object to the `values` argument of scale_color_manual (or scale_fill_manual, if you want fill):


``` r
ggplot(alaska_lake_data) + 
  geom_point(aes(x = pH, y = water_temp, fill = park), size = 5, shape = 21, color = "black") +
  scale_fill_manual(values = custom_colors_for_lakes) +
  theme_classic()
```

<img src="index_files/figure-html/unnamed-chunk-48-1.png" alt="" width="100%" style="display: block; margin: auto;" />

# templates {-}

## matrix analyses

There is **one** matrix-analysis function in this course: `runMatrixAnalysis()`. If you meet older
material calling `runMatrixAnalyses()`, with an "es" on the end, that was a wide-data-only version and
it was retired in September 2026 — calling it now returns a message telling you what to use instead.

### basic template: a wide data frame

A **wide** data frame has one row per sample and one column per analyte. `chemical_blooms` is exactly
that shape: a `label` column naming each plant, and then one column for each compound class.


``` r

runMatrixAnalysis(
  data = chemical_blooms,
  analysis = "pca",
  columns_w_values_for_single_analyte = c(
    "Alkanes", "Sec_Alcohols", "Others", "Fatty_acids", "Alcohols",
    "Triterpenoids", "Ketones", "Other_compounds", "Aldehydes"
  ),
  columns_w_sample_ID_info = c("label")
)
```

That is the whole basic call, and it is only four questions:

- `data` — which table.
- `analysis` — which analysis. `"pca"`, `"hclust"`, `"kmeans"`, `"dist"` and the rest are listed in
  the full template below.
- `columns_w_values_for_single_analyte` — which columns hold the **numbers**. One column per analyte.
- `columns_w_sample_ID_info` — which column (or columns) **name a sample**. If it takes two columns
  together to identify a sample, list both.

If your data are **long** instead — one row per sample per analyte, with the analyte names stacked in
a single column — then swap `columns_w_values_for_single_analyte` for the pair
`column_w_names_of_multiple_analytes` and `column_w_values_for_multiple_analytes`. Everything else
stays the same.

### full template


``` r

runMatrixAnalysis(
  data, # data to use for analysis
  analysis = c(
      "pca", "pca_ord", "pca_dim", # PCA
      "mca", "mca_ord", "mca_dim", # MCA (PCA on categorical data)
      "mds", "mds_ord", "mds_dim", # MDS
      "tsne", "dbscan", "kmeans", # Clustering
      "hclust", "hclust_phylo" # Hierarchical clustering
  ),
  parameters = NULL,
  column_w_names_of_multiple_analytes = NULL,
  column_w_values_for_multiple_analytes = NULL,
  columns_w_values_for_single_analyte = NULL,
  columns_w_additional_analyte_info = NULL,
  columns_w_sample_ID_info = NULL,
  transpose = FALSE, # default = FALSE, this chooses whether to transpose the data
  distance_method = c( # the distance metric to use in computing a distance matrix
    "euclidean", "manhattan",
    "gower" # for mixed numeric / categorical data; computed with cluster::daisy
  ),
  agglomeration_method = c( # the clustering method to use in heirarchical clustering
      "ward.D2", "ward.D", "single", "complete",
      "average", # (= UPGMA)
      "mcquitty", # (= WPGMA)
      "median", # (= WPGMC)
      "centroid" # (= UPGMC)
  ),
  tree_method = c( # how a tree is built, for analysis = "hclust" / "hclust_phylo"
    "linkage_dendrogram", # DEFAULT. Hierarchical clustering proper: uses agglomeration_method,
                          # and returns bootstrap support values.
    "neighbor_joining"    # The phylogenetic method. Works from the distance matrix alone, so it
                          # IGNORES agglomeration_method, and gives no bootstrap values.
  ),
  unknown_sample_ID_info = NULL,
  components_to_return = 2, # how many principal components to return
  scale_variance = NULL, # default = TRUE for EVERY analysis: centers each column and divides it by
                         # its standard deviation, so no single large-valued variable dominates the
                         # distances. Pass FALSE for compositional data (every column a share of the
                         # same whole), where the columns are already on one scale.
  na_replacement = c("mean", "none", "zero", "drop"), # default = "mean", this chooses what to do with missing values
  output_format = c("wide", "long"), # default = "wide". For analysis = "dist" this chooses the
                                     # RETURN TYPE: "wide" gives a base R `dist` object, "long"
                                     # gives one row per PAIR of samples, which is what you want
                                     # if you are about to build a network from the distances.
)
```

## models

Models in this course use two functions: `buildModel()` builds a model from a table, and
`predictWithModel()` uses that model to make predictions for a table. (If you meet older material
calling `buildModel2()`, it is the same function under its old name.)

### basic template: one predictor, one response


``` r

my_model <- buildModel(
  data = metabolomics_data,
  model_type = "linear_regression",
  predictors = "iso-Leucine",
  response = "Valine"
)

my_predictions <- predictWithModel(
  data = metabolomics_unknown,
  model = my_model
)
```

That is the whole basic workflow, and `buildModel()` is only four questions:

- `data`: which table to build the model from. It must have no missing values in the columns the
  model uses (fill them in with `impute()` or remove those rows first).
- `model_type`: which kind of model. The options are listed in the full template below.
- `predictors`: which column (or columns) the model predicts **from**. For more than one, use
  `c("col_1", "col_2")`.
- `response`: which **one** column the model predicts.

`predictWithModel()` is only two questions: which table to predict for (`data`), and which model to
use (`model`, the whole output of `buildModel()`). The new table needs every predictor column, but it
does not need the response. What comes back is that same table with new columns added:

- regression models add `predicted_<response>`, for example `predicted_Valine`.
- classification models add one `probability_<class>` column per class, plus `predicted_class`.

### full template: buildModel()


``` r

buildModel(
  data, # the table to build the model from; no missing values in the columns the model uses
  model_type = c(
    "linear_regression",            # predicts a number with a straight-line relationship
    "random_forest_regression",     # predicts a number with a random forest
    "random_forest_classification", # predicts a category with a random forest
    "logistic_regression",          # predicts one of two categories
    "contrastive_learning"          # builds an embedding rather than a prediction
  ),
  predictors = NULL, # the column(s) to predict from, e.g. c("iso-Leucine", "Leucine")
  response = NULL,   # the one column to predict
  formula = NULL, # an alternative to predictors + response, for linear_regression only:
                  #   response ~ predictor                 one predictor
                  #   response ~ predictor_1 + predictor_2 each group its own intercept,
                  #                                        one shared slope
                  #   response ~ predictor_1 * predictor_2 each group its own intercept AND slope
                  # Give either formula, or predictors and response, never both.
  scale_variance = FALSE, # TRUE scales each numeric predictor to mean 0 and standard deviation 1
                          # before fitting, so coefficients can be compared across predictors.
                          # The response is never scaled. predictWithModel() scales new data the
                          # same way automatically, so new tables always go in as measured.
  fold_cross_validation = 10, # random forests only: the number of folds used in cross-validation
                              # (2 or more)
  optimization_parameters = list( # random forests only: the grid of settings to try
    n_vars_tried_at_split = seq(10, 20, 5), # how many predictors each split may choose from
    n_trees = seq(100, 200, 50),            # how many trees in the forest
    min_leaf_size = 1                       # the fewest samples allowed in a leaf
  )
)
```

The output is a list. The parts you will use most:

- `$model_type`, `$response` and `$predictors`: what the model is and what it relates.
- `$model`: the fitted model itself.
- `$metrics`: how well the model performs.

### full template: predictWithModel()


``` r

predictWithModel(
  data,  # the table to predict for; it needs every predictor column the model was built on
  model  # the output of buildModel() (the whole list, or just its $model)
)
```

`predictWithModel()` works out the model type from the model itself, so you never need to tell it.
It can only predict for groups the model has seen: if the new table contains a category that was not
in the table used to build the model, it stops and says so.

# loading analyzeGCMSdata {-}

This page explains how to load a simple application for integrating and analyzing GC-MS data. With the app, you can analyze .CDF.csv files. CDF.csv files contain essentially all the data from a GC-MS run, and can be exported from most GC-MS systems using the software provided by the manufacturer. To run the application, use the following guidelines:

1. Create a new folder on your hard drive and place your CDF.csv file into that folder. It doesn't matter what the name of that folder is, but it must not contain special characters (including a space ` ` in the name). For example, if my CDF.csv file is called "sorghum_bicolor.CDF.csv", then I might create a folder called `gc_data` on my hard drive, and place the "sorghum_bicolor.CDF.csv" file in that folder.

2. In R or RStudio, run the source command shown below. You will need to do this every time you re-open R or RStudio. This command will load the `analyzeGCMSdata` function into your R or RStudio environment. Note that you will need to be connected to the internet for this to work. The first time you run this command, a bunch of tools required for the analysis will be installed. It might take a while! Later runs of the command will not have this install portion - the app will just open straight away.


``` r
source("https://thebustalab.github.io/phylochemistry/modules/gcms.R")
```

If the command was run successfully you should see something like:
<img src="https://thebustalab.github.io/integrated_bioanalytics/images/success.png" alt="" width="100%" style="display: block; margin: auto;" />
 \

3. In R or RStudio, run the `analyzeGCMSdata` command on the *folder* that contains your CDF.csv file. Do not run the command on the CDF.csv file itself, that will not work. For example, if my CDF.csv file is called "sorghum_bicolor.CDF.csv", and is inside the folder called `gc_data`, then I would run the following:
 \

If you are on a Mac, *use single forward slashes*. For example:

``` r
analyzeGCMSdata("/Volumes/My_Drive/gc_data")
```
 \

If you are on a PC, you may need to use double back slashes. For example:

``` r
analyzeGCMSdata("C:\\Users\\My_Profile\\gc_data")
```
 \

The first time you open your CDF.csv datafile, it may take a while to load. Once the new RShiny window opens, press shift+q to load the chromatogram(s).

# using analyzeGCMSdata {-}

## basic usage of analyteGCMSdata {-}

As a reference, below are the key commands used to operate the integration app. This is the information that is covered in the overview video.

To control the chromatogram window:

* shift + q = update
* shift + a = add selected peak
* shift + r = remove selected peak
* shift + z = save table

To control the mass spectrum window:

* shift+1 = extract mass spectra from highlighted chromatogram region, plot average mass spectrum in panel 1.
* shift+2 = refresh mass spectrum in panel 1. This is used for zooming in on a region of the mass spectrum that you have highlighted. A spectrum needs to first be extracted for this to be possible.
* shift+3 = extract mass spectra from highlighted chromatogram region, subtract their average from the mass spectrum in panel 1.
