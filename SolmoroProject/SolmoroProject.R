#------------------------------------------------------#
#Kriztian Mer J. Solmoro                              
#Section: AB-5L                             
#CMSC 150 Project
options(width=200, digits = 4)
#------------------------------------------------------#
#install.packages("shiny")
#install.packages("bslib")
#install.packages("DT")
library(shiny)
library(bslib)
library(DT)
#-------------------------------------------------------------------------------------------------------------#
#Load Data from CSV
#-------------------------------------------------------------------------------------------------------------#
ProjectDetails <- read.csv("PollutantReductions.csv", header = T, sep = ",")
TargetMinimum <- read.csv("TargetMinimum.csv", header = T, sep = ",")


#-------------------------------------------------------------------------------------------------------------#
#Get input from user
#-------------------------------------------------------------------------------------------------------------#
userInput <- c(1:30)
selectedProjects <- ProjectDetails[ProjectDetails$No. %in% userInput, ]
#print(selectedProjects)

#-------------------------------------------------------------------------------------------------------------#
#For Matrix Dimensions
#-------------------------------------------------------------------------------------------------------------#
numOfProjects <- nrow(selectedProjects)
numOfTarget <- nrow(TargetMinimum)

#-------------------------------------------------------------------------------------------------------------#
#Build the Tableau
#This function builds the tableau directly in the converted dual problem form 
#without having to go to the primal problem phase
#-------------------------------------------------------------------------------------------------------------#
BuildTableau <- function(selectedProjects, TargetMinimum, numOfProjects, numOfTarget) 
{
  #rows are number of selected projects plus the objective row
  rowNum <- numOfProjects + 1
  rowName1 <- paste0("x", 1:numOfProjects)
  rowNameOfficial <- c(rowName1, "Z")
 # print(rowName)
  #columns are the number of pollutants + number of projects 
  # + slack variables + the Z column + the solution column
  colNum <- numOfTarget + (numOfProjects*2) + 2
  colName1 <- paste0("y", 1:(numOfTarget + numOfProjects))
  colName2 <- paste0("x", 1:numOfProjects)
  colNameOfficial <- c(colName1, colName2, "Z", "Solution")
  
  #---------create the matrix---------------
  DualMatrix <- matrix(0, nrow = rowNum, ncol = colNum,
                byrow = T, dimnames = list(rowNameOfficial, colNameOfficial))
  
  #----------assign values--------------------
  #access the pollutant columns from the csv  
  pollutantData <- selectedProjects[, c("CO2..tons.", "NOx..tons.", "SO2..tons.", "PM2.5..tons.", "CH4..tons.", 
                                        "VOC..tons.", "CO..tons.", "NH3..tons.", "BC..tons.", "N2O..tons.")]
  
  #assign the pollutantData to the constraint rows
  #[number of project rows, number of pollutants columns]
  DualMatrix[1:numOfProjects, 1:numOfTarget] <- as.matrix(pollutantData)
  
  #assign the target minimum to the Z row
  DualMatrix[rowNum, 1:numOfTarget] <- -(TargetMinimum$Min) #negative values
  
  #assign the "-1" to the constraint rows (negative since the equation x <= 20 i now flipped to -x >= -20)
  startCol <- numOfTarget + 1 #since there are 10 pollutants, start at col 11
  endCol <- numOfTarget + numOfProjects #if 4 projects are entered, then there will be 
                                        #20 columns (10 pollutants + 4 projects + 4 slacks + Z + solution) 
                                        #place 1 only until column 14
  DualMatrix[1:numOfProjects, startCol:endCol] <- -diag(numOfProjects)
  
  #Assign the limit of 20
  DualMatrix[rowNum, startCol:endCol] <- 20
  
  #Assign the slack variable 1s
  startSlack <- endCol + 1 #starting from right after the constraints for 20
  endSlack <- endCol + numOfProjects #ending at right before the Z and Solution
  DualMatrix[1:numOfProjects, startSlack:endSlack] <-diag(numOfProjects)
  
  #Assign the final 1 at Z
  DualMatrix[rowNum, (colNum-1)]<-1 #2nd to the last column
  
  #Assign the values for the solution column
  DualMatrix[1:numOfProjects, colNum] <- selectedProjects$Costs
  
  #print(DualMatrix)
  return(DualMatrix)
}

#ProjectTableau <- BuildTableau(selectedProjects, TargetMinimum, numOfProjects, numOfTarget)


#-------------------------------------------------------------------------------------------------------------#
#Finding pivot column
#-------------------------------------------------------------------------------------------------------------#
findPCol <- function(tab)
{
  n <- nrow(tab)
  
  lastRow <- tab[n,] #record the last row
  
  #exclude the Z value and solution column
  objective <- lastRow[-c(length(lastRow), length(lastRow)-1)]
  
  #get the smallest or the largest negative value
  largestNegative <- min(objective)
  
  if(largestNegative >=0)
  {
    return(NULL)
  }
  
  return(which.min(objective))
}

#-------------------------------------------------------------------------------------------------------------#
#Finding Pivot Row
#-------------------------------------------------------------------------------------------------------------#
findPRow <- function(tab, pivotCol)
{
  n <- nrow(tab)
  m <- ncol(tab)
  TR <- c() #assign the TR values of each row, aligned with the indeces on the actual tableau, for later picking
  
  for(i in 1:(n-1)) #iterate through the rows except the last row(objective row)
  {
    if(tab[i,pivotCol] <= 0)
    {
      TR <- c(TR, Inf) #replace it with infinity so that it will never be chosen as the smallest value
    } 
    else
    { #divide the element from the last column to with the element from the pivot column 
      ratio <- tab[i,m] / tab[i, pivotCol]
      TR <- c(TR, ratio)
    }
    
  }#end of for loop
  
  #If all turned out to be Infinity, then the problem is infeasible
  if(all(TR == Inf))
  {
    return(NULL)
  }
  
  return(which.min(TR)) #choose the index of the minimum value which should be aligned with its index in the tableau
}

#-------------------------------------------------------------------------------------------------------------#
#Simplex proper
#-------------------------------------------------------------------------------------------------------------#
Simplex <- function(tab, selectedProjects)
{
  n <- nrow(tab)
  m <- ncol(tab)
  columnNames <- colnames(tab)
  slackCols <- which(startsWith(colnames(tab), "x"))   #find the columns for the slack variables
  
  #CHANGES
  iterationList <- list()
  solutionList <- list()
  
  
  #set a variable for status of the linear programming, assume it will be optimal
  #but change later to "infeasible" when encountering an error
  status <- "OPTIMAL"
  
  #integer value for pivot column
  pivotCol <- findPCol(tab)
  
  #count the number of iterations and counter for list index
  iterCount <- 1
  
  #Save initial state
  iterationList[[1]] <- tab #save initial matrix first
  
  #calculate basic solution
  if(length(slackCols > 0))
  {
    currentSol <- c(tab[n, slackCols], "Z" = tab[n,m]) 
  }
  else
  {
    currentSol <- c("Z" = tab[n, m])
  }
  solutionList[[iterCount]] <- currentSol
  
  #continue the loop until there are valid pivot columns
  while(!is.null(pivotCol))
  {
    iterCount <- iterCount + 1
    #integer value for which row
    pivotRow <- findPRow(tab, pivotCol)
    if(is.null(pivotRow))
    {
      #instead of returning null, we now only break the loop to keep the iterations so far
      #even if infeasible
      iterationList[[iterCount]] <- tab
      solutionList[[iterCount]] <- c(tab[n, slackCols], "Z" = tab[n,m])
      status <- "INFEASIBLE"
      #return(NULL)
      break
    }
    
    
    #get the pivot element
    pivotElement <-  tab[pivotRow, pivotCol]
    
    if(pivotElement == 0)
    {
      status <- "INFEASIBLE"
      iterationList[[iterCount]] <- tab
      solutionList[[iterCount]] <- c(tab[n, slackCols], "Z" = tab[n,m])
      
      break
    }
    
    #normalize the pivot row
    tab[pivotRow,] <- tab[pivotRow,]/pivotElement
    
    #update variable name
    rownames(tab)[pivotRow] <- columnNames[pivotCol]
    
    #row elimination
    for(j in 1:n)
    {
      if(j == pivotRow) {next} #so that 1's remain untouched
      normRow <- tab[j,pivotCol] * tab[pivotRow,]
      tab[j,] <- tab[j,] - normRow
      #print(paste("New Row:", tab[j,]))
    }#end of for loop for row elimination
    
    #save the current matrix iteration
    iterationList[[iterCount]] <- tab
    
    #calculate basic solution
    currentSol <- c(tab[n, slackCols], "Z" = tab[n,m])
    solutionList[[iterCount]] <- currentSol
    
    pivotCol <- findPCol(tab) #find the next pivot column
    #print(tab)
  }#end of while loop  
  
  if(length(slackCols > 0))
  {
    #---formulate the basic solution table------
    basicSolution <- matrix(c(tab[n, slackCols], tab[n,m]), nrow = 1) #take the values from the last row of the slack columns for the solutions
    colnames(basicSolution) <- c(colnames(tab)[slackCols], "Z")  #update column names
    #-----for cost breakdown-------
    #get the slack values from the last row
    numOfUnits <- tab[n, slackCols]
  } else {
    basicSolution <- NULL
    numOfUnits <- 0
  }
  
 
  #Cost breakdown
  cbreakDown <- tryCatch({
    CBD <- data.frame("Mitigation Project" = selectedProjects$MitigationOptions,
               "Number of Project Units" = as.numeric(numOfUnits), #call as.numeric to extract numbers from column format
               "Cost($)" = as.numeric(numOfUnits)*selectedProjects$Costs,
               check.names = F) #keep column names as they are
    
    if(status == "OPTIMAL")
      {
        #for floating point errors
        #filters them to only include the ones with value less than 0.000001 (or int his case, 0)
        CBD <- CBD[CBD$"Number of Project Units" > 1e-5,]
      } else 
        {
         CBD[0,]
        }
  }, error = function(e) NULL)
  
  Solution <- list("Initial Matrix" = iterationList[[1]],
                   "Iterations" = iterationList,
                   "Solutions" = solutionList,
                   "Status" = status,
                   "Final Tableau" = iterationList[[iterCount]],
                   "Basic Solution" = basicSolution,
                   "Cost Breakdown" = cbreakDown,
                   "Total Cost" = tab[n,m])
  return(Solution)
  
}#end of simplex

# result <- Simplex(ProjectTableau, selectedProjects)
# print(result)
#------------------------------------------------

#-------------------------------------------------------------------------------------------------------------#
#Write the result into csv files if not null
#-------------------------------------------------------------------------------------------------------------#
 # if(!is.null(result))
 # {
 #   write.csv(result[["Final Tableau"]], file = "Final Tableau1.csv")
 #   
 #   write.csv(result[["Basic Solution"]], file = "Basic Solution.csv")
 #   
 #   write.csv(result[["Cost Breakdown"]], file = "Cost Breakdown.csv")
 # }

#-------------------------------------------------------------------------------------------------------------#
#R Shiny
#-------------------------------------------------------------------------------------------------------------#

ui <- page_navbar(
  title = tags$div(
    tags$img(
      src = "appLogo.png",
      height = "70px",
      alt =   "Katharpolis"
    )
  ),
  
  id = "main",
  position = "static-top",
  bg = "#1a3115",
  collapsible = T,
  theme = bs_theme(bootswatch = "darkly"),
  
  header = tags$head(
    tags$link(rel = "icon", type = "image/png", href = "appLogo.png"),
    tags$link(rel = "stylesheet", type = "text/css", href = "styles.css")
  ),
  window_title = "CMSC 150 Project: Katharpolis",
  
  nav_spacer(),
  
  #-------------------------------------------
  #Home Panel : Welcome page, introduction
  #-------------------------------------------
  nav_panel(title = "Home", class = "home-panel", 
            card( 
              class="hero-card",
              div( 
                class = "behind",
                div(
                 class = "hero-container",
                  img(
                    class = "hero-img",
                    src = "background.png",
                  ),
                 img(src = "logoTitle1.png", class = "logo-title"),
                  div(
                    class = "hero-text",
                    h1("welcome")
                  )
                )
              ),
              div(
                class = "info",
                img(src = "info.png")
              )
            )
          ),
  
  #-------------------------------------------
  #Project Panel : Describes the projects
  #-------------------------------------------
  nav_panel(title = "Projects", class = "project-panel",
              h2("Projects"),
              p("Our app enlists 30 different pollutant-mitigating projects, 
                each with their own specialties in terms of targeting specific 
                pollutants. Their implementation ensures not just short-term 
                goals, but positive changes in the environment of your city for generations."),
            
              hr(),
              
              uiOutput("projects_panel")
              ),
  #-------------------------------------------
  #Solver Panel : Does the actual optimization
  #-------------------------------------------
  nav_panel(title = "Solver", class = "solver-panel",
            sidebarLayout(
              sidebarPanel(
                class="checkbox-panel",
                checkboxGroupInput("userInput", 
                                   h4("Select Mitigation Projects"),
                                   choices = setNames(ProjectDetails$No., ProjectDetails$MitigationOptions)),
                                   actionButton("solveButton", "Solve Simplex"), 
                                   actionButton("selectAll", "Select All"),
                                   actionButton("deselectAll", "Deselect All")#end of checkbox
                 ),#end of sidebar panel
              mainPanel(
                card(
                  id = "opt_stat",
                  card_header("Optimization Status"),
                  verbatimTextOutput("status_msg")
                ),
                br(),
                #different tabs for the different parts of the solver
                tabsetPanel(
                  
                  #basic table for the cost breakdown
                  tabPanel("Cost Breakdown", tableOutput("cost_breakdown"), class="cb-tab"),
                  
                  #initial matrix
                  tabPanel("Initial Matrix", card(
                    full_screen = T,
                    card_header("Initial Matrix"),
                    DTOutput("initial_matrix"))),
                  
                  #Iteration tabs
                  tabPanel("Iterations", uiOutput("iteration_container")),
                  
                  #tab for the final tableau and basic solution
                  tabPanel("Final Results", 
                           #card for final tableau
                           card(
                             full_screen = T,
                             card_header("Final Tableau"),
                             DTOutput("final_tableau")
                           ),
                           #card for final basic solution
                           card(
                             full_screen = T,
                             card_header("Basic Solution"),
                             DTOutput("final_solution")
                           )
                        ),
                  #tab showing the pollutant reductions
                  tabPanel("Target Mitigation",
                           div(
                             class = "target_mitigation",
                             card(
                               card_header("Pollutant Reductions"),
                               uiOutput("target_mitigationRes"),
                               hr(),
                               
                               tableOutput("pol_table")
                             )
                           )
                           )
                  )
                )
              )
            ), #end of solver nav
  nav_item(tags$div(style = "width: 30px;")) #dummy for spacing only
  
)

#-------------------------------------------------------------------------------------------------------------#
#Integrating UI to Code
#-------------------------------------------------------------------------------------------------------------#

server <- function(input, output, session) {
  #-------------------------------------------
  #Project Panel Logic
  #-------------------------------------------
  output$projects_panel <- renderUI({
    
    #this entire block basically dictates what the accordion panels will contain
    #looping through the project details in the csv and place it in the panel object
    panels <- lapply(1:nrow(ProjectDetails), function(i){
      project <- ProjectDetails[i,] #for each project i, place it in the projects variable
      imgName <- project$projImg #to access the project names
      
      #creating the layout of the accordion
      accordion_panel(
        title = paste0(project$No., ". ", project$MitigationOptions),
        
        div(class = "project-card",
              
            #image part
            div(class = "img-box",
                tags$img(src = paste0("projImg/", imgName),
                         class = "projectImg",
                         onerror = "this.src='images/placeholder.jpg;'")
                ),
            
            #information part
            div(class = "project-info",
                h4(paste("Cost: $", format(project$Costs, big.mark=","))),
                h4("Pollutant Reductions (tons):"),
                
                tags$ul(class = "pollutant-list",
                        tags$li(paste("CO2:", project$CO2..tons.)),
                        tags$li(paste("NOx:", project$NOx..tons.)),
                        tags$li(paste("SO2:", project$SO2..tons.)),
                        tags$li(paste("PM2.5:", project$PM2.5..tons.)),
                        tags$li(paste("CH4:", project$CH4..tons.)),
                        tags$li(paste("VOC:", project$VOC..tons.)),
                        tags$li(paste("CO:", project$CO..tons.)), # Adjusted name
                        tags$li(paste("NH3:", project$NH3..tons.)),
                        tags$li(paste("BC:", project$BC..tons.)),
                        tags$li(paste("N2O:", project$N2O..tons.))
                  
                        )
                )
            )
      )
    })
    
    do.call(accordion, c(list(id = "projectAccordion", open=F), panels))
  })
  
  
  #-------------------------------------------
  #Solver Panel Logic
  #-------------------------------------------
  #place observers for when the user clicks select all or deselect all
  observeEvent(input$selectAll, {
    updateCheckboxGroupInput(session, "userInput", selected = ProjectDetails$No.)
  })
  
  observeEvent(input$deselectAll, {
    updateCheckboxGroupInput(session, "userInput", selected = character(0))
  })
  
  #Runs when the solve button is clicked
  solution <- eventReactive(input$solveButton, #from the input(ui), listen to the element with id "solveButton"
                            {
                              selected <- as.numeric(input$userInput)
                              
                              if(length(selected)==0) return(NULL) #If nothing is selected, return null, for later to show a pop up msg
                              
                              #access data
                              selectedProjects <- ProjectDetails[ProjectDetails$No. %in% selected, ]
                              #from matrix dimensions
                              numOfProjects <- nrow(selectedProjects)
                              numOfTarget <- nrow(TargetMinimum)
                              
                              #call function to build the tableau
                              Tableau <- BuildTableau(selectedProjects, TargetMinimum, numOfProjects, numOfTarget)
                              #call the function to run simplex
                              Result <- Simplex(Tableau, selectedProjects)
                              
                              return(Result) #this returns the labeled list to be accessed later
                            })
                            
    output$status_msg <- renderText({
      inputResult <- solution()
      #tell the user to select projects if tried to solve without selecting any
      if(is.null(inputResult))
      {
        return("Please select projects!")
      }
      
      #if infeasible, tell the user
      if(inputResult$Status == "INFEASIBLE")
      {
        return("The problem is infeasible with the current selected projects!")
      }
      
      #default                                                                                  #separate into thousands
      return(paste("Optimal Solution Found\nTotal Cost: $", format(inputResult[["Total Cost"]], big.mark=",", nsmall=4)))
    })
    
    #-------------------------Render the outputs for each of the tab-------------------
    #for cost breakdown
    output$cost_breakdown <- renderTable({ solution()[["Cost Breakdown"]]}, digits = 4)
    
    #for initial matrix, place inside a card for more compact display
    output$initial_matrix <- renderDT({
      if(is.null(solution()))
      {
        return()
      }
      
      mat <- solution()[["Initial Matrix"]]
      roundedMat <- round(mat, 4) #round to 4 decimal places
      
      datatable(
        roundedMat,
        options = list(
          scrollX = T,
          dom = 't',
          paging = F,
          ordering = F
        ),
        rownames = T,
        class = 'cell-border stripe'
      )
    })
    
    #for the final tableau
    output$final_tableau <- renderDT({ 
        results <- solution()
        if(is.null(results))
        {
          return(NULL)
        }
        
        tab <- results[["Final Tableau"]]
        roundedTab <- round(tab, 4)
        
        datatable(
          roundedTab,
          options = list(
            scrollX = T,
            dom = 't',
            paging = F,
            ordering = F
          ),
          rownames = T,
          class = 'cell-border stripe'
        )
      })
    
    #for the final lsolution
    output$final_solution <- renderDT({
      results <- solution()
      if(is.null(results))
      {
        return(NULL)
      }
      
      roundedSol = round(results[["Basic Solution"]], 4)
      
      datatable(
        roundedSol,
        options = list(
          scrollX = T,
          dom = 't',
          paging = F,
          ordering = F
        ),
        rownames = T,
        class = 'cell-border stripe'
      )
    })
    
    #for the iterations, use accordions
    output$iteration_container <- renderUI({
      results <- solution()
      
      if(is.null(results))
      {
        return(NULL)
      }
      
      iterationList <- results$Iterations
      
      #create the list of accordion panels
      iterationPanels <- lapply(seq_along(iterationList), function(i)
        {
        accordion_panel(
          title = paste("Iteration", i),
          tagList(
            
            card(
              full_screen = T,
              card_header("Tableau Matrix"),
              DTOutput(paste0("tab_", i))
            ),
      
            br(),
            
            card(
              height = "200px",
              full_screen = T,
              card_header("Basic Solution Values"),
              DTOutput(paste0("bs_", i))
            )
          )
        )
      })
      do.call(accordion, c(list(id = "iterationAccordion", open = FALSE), iterationPanels))
    })
    
    #to handle iterations dynamically as new ones are added to the iterationList
    observe({
      results <- solution()
      if(is.null(results))
      {
        return()
      }
      
      iterList <- results$Iterations
      solList <- results$Solutions
      
      #if they are not the same, it means the programming was interrupted(infeasible)
      if(length(iterList) != length(solList)) return()
      
      lapply(seq_along(iterList), function(i)
        {
        local({
          thisi <- i
          
          #render tableaus
          output[[paste0("tab_", thisi)]] <- renderDT({
            tab <- iterList[[thisi]]
            roundedTab <- round(tab, 4)
            
            datatable(
              roundedTab,
              options = list(
                scrollX = T,
                dom = 't',
                paging = F,
                ordering = F
              ),
              rownames = T,
              class = 'cell-border stripe'
            )
          })
          
          #render basic solution
          output[[paste0("bs_", thisi)]] <- renderDT({
            
            tryCatch({
              solVector <- solList[[thisi]]
              if(is.null(solVector)) {return(NULL)}
              
              roundedSol <- round(t(as.matrix(solVector)), 4)
              
              datatable(
                roundedSol,
                options = list(
                scrollX = T,
                dom = 't',
                paging = F,
                ordering = F
                ),
                rownames = T,
                class = 'cell-border stripe'
              )
            }, error = function(e) NULL)
            
          })
        })
      })
      
    })
    #-for showing the mitigated pollutants-
    output$target_mitigationRes <- renderUI ({
      results <- solution()
      
      if(is.null(results)) {return(NULL)}
      #if the problem is infeasible. show a card 
      if(results$Status == "INFEASIBLE") {
        return(
            div( class = "infeasible_msg",
              h3(icon("exclamation-triangle"), "Problem is Infeasible, Minimum atrget not reached!")
            )
          
          
        )
      }
      #otherwise, show the graph
      tagList(
        h5("Minimum Target vs. Reductions reached"),
        tableOutput("target_table")
      )
    })
    #rendering the graph itself
    output$target_table <- renderTable({
      results <- solution()
      if(is.null(results) || results$Status != "OPTIMAL") {return (NULL)}
      #get the units
      finalTab <- results[["Final Tableau"]]
      n <- nrow(finalTab)
      slacks <- which(startsWith(colnames(finalTab), "x"))
      units <- as.numeric(finalTab[n, slacks])
      #get the reductions
      selected <- as.numeric(input$userInput)
      projects <- ProjectDetails[ProjectDetails$No. %in% selected, ]
      pollutants <- c("CO2..tons.", "NOx..tons.", "SO2..tons.", "PM2.5..tons.", "CH4..tons.", 
                      "VOC..tons.", "CO..tons.", "NH3..tons.", "BC..tons.", "N2O..tons.")
      
      reductionMat <- as.matrix(projects[, pollutants])
      reached <- as.vector(units %*% reductionMat)
      
      plotMat <- rbind(TargetMinimum$Min, reached)
      colnames(plotMat) <- TargetMinimum$Pollutant
      
      reductionTab <- data.frame(
        "Pollutant" = TargetMinimum$Pollutant,
        "Target Minimum" = TargetMinimum$Min,
        "Reached Reductions" = round(reached,4),
        check.names = F
      )
      
      return(reductionTab)
    })
}

shinyApp(ui, server)