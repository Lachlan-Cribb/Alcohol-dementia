# Add event indicators to data
add_event_indicators <- function(data) {
    data <- annual_indicators_for_events(data, "Dementia")
    data <- annual_indicators_for_events(data, "Cancer")
    data <- annual_indicators_for_events(data, "CVD_protocol")
    data <- annual_indicators_for_events(data, "Death")
    data
}

# Convert days to event to annual event indicator
annual_indicators_for_events <- function(data, event) {
    for (i in 1:11) {
        # definitions
        var <- paste0("AV", i, "_", event)
        limit <- 365 * i
        event_dsr <- paste0(event, "_DSR")
        visit_dsr <- paste0("AV", i, "_DSR")
        next_visit <- ifelse(i < 11, i + 1, i)
        next_visit_dsr <- paste0("AV", next_visit, "_DSR")
        # conditions
        has_event <- data[[event]] == 1
        event_within_limit <- data[[event_dsr]] < limit
        event_before_next_visit <- is.na(data[[next_visit_dsr]]) |
            data[[event_dsr]] < data[[next_visit_dsr]]

        # create indicator
        data[[var]] <- fcase(
            has_event & event_within_limit & event_before_next_visit ,
                                                                   1 ,
            !has_event & event_within_limit                          ,
            NA                                                       ,
            default = 0
        )
    }
    data
}

total_weekly_alcohol <- function(data) {
    data[,
        BL_num := fcase(
            BL_AlcNo == 1 ,
             1.5          ,
            BL_AlcNo == 2 ,
             3.5          ,
            BL_AlcNo == 3 ,
             6.5          ,
            BL_AlcNo == 4 ,
            10.5          ,
            BL_AlcNo == 5 ,
            16.5          ,
            BL_AlcNo == 6 ,
            24
        )
    ]

    data[,
        BL_days := fcase(
            BL_AlcDays == 1 ,
            0.5             ,
            BL_AlcDays == 2 ,
            1.5             ,
            BL_AlcDays == 3 ,
            3.5             ,
            BL_AlcDays == 4 ,
            5.5             ,
            BL_AlcDays == 5 ,
            7
        )
    ]
}
